"""Comparisons of groups of samples: what they are, where they are kept, and their results.

A comparison names its groups (each a list of samples: a seed's lineage, or one run), the contrasts to test
(a preset: each group against a reference, every pair, each against the one before it, or a trend over an
order), how each sample's value is made (``samples.settings``) and the test's settings. It is kept as a small
YAML file -- the recipe, not the results: opening it reads the samples again, and says when one has gone.

``compute`` runs ``stats.compare`` on it; ``auto_groups`` finds the groups the runs on this machine already
form (the seeds of one variant: ``workbench_runs.seed_set``).
"""
from __future__ import annotations

import csv
import io
import re
from pathlib import Path

import numpy as np

from viva_wholecell_explorer import samples as samples_mod
from viva_wholecell_explorer import stats

PRESETS = {"reference": "each group against a reference", "pairs": "every pair of groups",
           "steps": "each group against the one before it", "trend": "a linear trend over the groups in order"}
FILE_VERSION = 1


def slug(name: str) -> str:
    s = re.sub(r"[^A-Za-z0-9._-]+", "-", str(name or "").strip()).strip("-.")
    if not s:
        raise ValueError("a comparison needs a name")
    return s[:80]


def normalize(spec: dict) -> dict:
    """The comparison, checked: at least two groups with distinct names, each with samples; a known preset
    whose reference or order names those groups. Raises ValueError saying what is wrong."""
    if not isinstance(spec, dict):
        raise ValueError("a comparison is an object")
    name = str(spec.get("name") or "").strip()
    groups = []
    for g in spec.get("groups") or []:
        gname = str((g or {}).get("name") or "").strip()
        smp = []
        for x in (g or {}).get("samples") or []:
            if isinstance(x, dict) and (x.get("lineage") or x.get("run")):
                kind = "lineage" if x.get("lineage") else "run"
                smp.append({kind: str(x[kind]), **({"label": str(x["label"])} if x.get("label") else {})})
            else:
                raise ValueError(f"a sample of {gname or 'a group'} names neither a lineage nor a run")
        if not gname:
            raise ValueError("every group needs a name")
        if not smp:
            raise ValueError(f"group {gname!r} has no samples")
        groups.append({"name": gname, "samples": smp})
    names = [g["name"] for g in groups]
    if len(groups) < 2:
        raise ValueError("a comparison needs at least two groups")
    if len(set(names)) != len(names):
        raise ValueError("two groups have the same name")
    keys = [tuple(sorted(s.items())) for g in groups for s in g["samples"]]
    if len(set(k for k in keys)) != len(keys):
        raise ValueError("a sample is in more than one group")
    design = dict(spec.get("design") or {})
    preset = design.get("preset") or "reference"
    if preset not in PRESETS:
        raise ValueError(f"unknown preset {preset!r}")
    out_design = {"preset": preset}
    if preset == "reference":
        ref = design.get("reference") or names[0]
        if ref not in names:
            raise ValueError(f"the reference {ref!r} is not a group")
        out_design["reference"] = ref
    if preset in ("steps", "trend"):
        order = list(design.get("order") or names)
        if sorted(order) != sorted(names):
            raise ValueError("the order must list every group once")
        out_design["order"] = order
    st = dict(spec.get("stats") or {})
    try:
        alpha = float(st.get("alpha", 0.05))
        min_lfc = float(st.get("min_lfc", 0.0))
    except (TypeError, ValueError):
        raise ValueError("alpha and min_lfc must be numbers") from None
    if not 0 < alpha < 1 or min_lfc < 0:
        raise ValueError("alpha must be between 0 and 1, min_lfc at least 0")
    return {"name": name, "groups": groups, "design": out_design, "value": samples_mod.settings(spec.get("value")),
            "stats": {"alpha": alpha, "min_lfc": min_lfc}}


def contrasts(spec: dict) -> dict:
    d, names = spec["design"], [g["name"] for g in spec["groups"]]
    if d["preset"] == "reference":
        return stats.against_reference(names, d["reference"])
    if d["preset"] == "pairs":
        return stats.all_pairs(names)
    if d["preset"] == "steps":
        return stats.steps(d["order"])
    return stats.trend(d["order"])


def sample_key(x: dict) -> str:
    return f"lineage:{x['lineage']}" if x.get("lineage") else f"run:{x['run']}"


# -- kept on disk ------------------------------------------------------------------------------------------------

class Store:
    """Saved comparisons: one ``<slug>.yaml`` each in ``folder``."""

    def __init__(self, folder):
        self.folder = Path(folder)

    def list(self) -> list:
        out = []
        for f in sorted(self.folder.glob("*.yaml")) if self.folder.is_dir() else []:
            try:
                spec = self.get(f.stem)
            except (OSError, ValueError):
                out.append({"name": f.stem, "broken": True})
                continue
            out.append({"name": spec["name"], "slug": f.stem, "groups": [g["name"] for g in spec["groups"]],
                        "samples": sum(len(g["samples"]) for g in spec["groups"]), "preset": spec["design"]["preset"]})
        return out

    def get(self, name: str) -> dict:
        import yaml
        f = self.folder / f"{slug(name)}.yaml"
        if not f.exists():
            raise FileNotFoundError(name)
        d = yaml.safe_load(f.read_text(encoding="utf-8")) or {}
        return normalize(d)

    def save(self, spec: dict) -> dict:
        import os
        import tempfile
        import yaml
        spec = normalize(spec)
        s = slug(spec["name"])
        self.folder.mkdir(parents=True, exist_ok=True)
        fd, tmp = tempfile.mkstemp(dir=self.folder, suffix=".tmp")
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            fh.write("# A comparison of groups of runs, kept by the Whole-Cell Explorer: the recipe, not the results.\n")
            yaml.safe_dump({"version": FILE_VERSION, **spec}, fh, sort_keys=False, allow_unicode=True)
        os.replace(tmp, self.folder / f"{s}.yaml")
        return dict(spec, slug=s)

    def delete(self, name: str) -> bool:
        f = self.folder / f"{slug(name)}.yaml"
        if f.exists():
            f.unlink()
            return True
        return False


# -- groups the runs already form --------------------------------------------------------------------------------

SEED_SUFFIX = re.compile(r"(\s*·\s*seed\s*\d+|[_-]?(lineage_)?seed[=_]?\d+|[_-]s\d+)$", re.IGNORECASE)


def auto_groups(lineages: list, seed_set, kept=None) -> list:
    """The seed sets of the lineages on this machine, one group each (``seed_set(path)`` -> its seeds), named
    after the lineage without its seed (and its study, when it has one); a lineage alone in its set is a group
    of one. Each set once. ``kept(path)``: what a lineage kept; one that kept no molecule counts is left out."""
    seen, out = set(), []
    for lin in lineages:
        if kept is not None and kept(lin["path"]) not in ("full history", "distilled"):
            continue
        try:
            ss = seed_set(lin["path"])
        except Exception:                    # noqa: BLE001 -- a lineage that cannot be read: left out
            continue
        seeds = [x for x in ss.get("seeds") or [] if kept is None or kept(x["path"]) in ("full history", "distilled")]
        key = tuple(sorted(x["path"] for x in seeds))
        if not key or key in seen:
            continue
        seen.add(key)
        label = str(lin.get("label") or lin.get("name") or Path(lin["path"]).name)
        base = SEED_SUFFIX.sub("", label) or label
        name = " · ".join(x for x in (ss.get("study"), base) if x)
        out.append({"name": name, "samples": [{"lineage": x["path"], "label": x.get("label") or x["path"]}
                                              for x in seeds],
                    "seeds": [x.get("seed") for x in seeds]})
    return out


# -- results -----------------------------------------------------------------------------------------------------

def _r(x, digits=4):
    return None if x is None or not np.isfinite(x) else float(f"{x:.{digits}g}")


def compute(spec: dict, read) -> dict:
    """The comparison's results. ``read(sample) -> {species: value}`` reads one sample (raises
    ``samples.NotRecorded`` or ValueError to say it cannot); such a sample is left out and listed."""
    spec = normalize(spec)
    vals, groups_of, used = [], [], []
    report = []
    for g in spec["groups"]:
        rows = []
        for x in g["samples"]:
            try:
                v = read(x)
                vals.append(v)
                groups_of.append(g["name"])
                rows.append({"key": sample_key(x), "label": x.get("label") or sample_key(x).split(":", 1)[1],
                             "ok": True, "molecules": len(v)})
                used.append(x)
            except (samples_mod.NotRecorded, ValueError, FileNotFoundError) as e:
                rows.append({"key": sample_key(x), "label": x.get("label") or sample_key(x).split(":", 1)[1],
                             "ok": False, "problem": str(e)})
        report.append({"name": g["name"], "samples": rows, "n": sum(r["ok"] for r in rows)})
    empty = [g["name"] for g in report if not g["n"]]
    if empty:
        raise ValueError(f"no sample of {', '.join(empty)} could be read")
    ids = sorted(set().union(*vals))
    x = np.array([[v.get(s, np.nan) for s in ids] for v in vals], dtype=float)
    cons = contrasts(spec)
    r = stats.compare(x, groups_of, cons, ids, alpha=spec["stats"]["alpha"], min_lfc=spec["stats"]["min_lfc"])
    calls = r.called()
    out_contrasts = []
    for k, c in enumerate(r.contrasts):
        st = r.status[:, k]
        out_contrasts.append({"name": c, "weights": cons[c], "tested": int(np.sum(st == stats.TESTED)),
                              "up": int(np.sum(calls[:, k] > 0)), "down": int(np.sum(calls[:, k] < 0)),
                              "on_off": int(np.sum(st == stats.ON_OFF)), "too_rare": int(np.sum(st == stats.TOO_RARE)),
                              "not_tested": int(np.sum(st == stats.NO_VARIANCE)), "missing": int(np.sum(st == stats.MISSING))})
    value = samples_mod.describe(spec["value"])
    methods = (f"Value per sample: {value}. Groups: "
               + ", ".join(f"{g['name']} (n={g['n']})" for g in report)
               + f". Contrasts: {PRESETS[spec['design']['preset']]}. Test on log2(value + {r.settings['pseudo']:g}): "
               + f"{r.test()}. Not tested if every group's mean < {r.settings['min_mean']:g}. "
               + f"Called at q < {r.settings['alpha']:g}.")
    return {"name": spec["name"], "spec": spec, "methods": methods, "groups": report, "contrasts": out_contrasts,
            "molecules": ids,
            "lfc": [[_r(v) for v in r.lfc[:, k]] for k in range(len(r.contrasts))],
            "q": [[_r(v, 3) for v in r.q[:, k]] for k in range(len(r.contrasts))],
            "ci": [[[_r(a), _r(b)] for a, b in zip(r.ci[0][:, k], r.ci[1][:, k])] for k in range(len(r.contrasts))],
            "status": [[str(s) for s in r.status[:, k]] for k in range(len(r.contrasts))],
            "call": [[int(c) for c in calls[:, k]] for k in range(len(r.contrasts))],
            "means": [[_r(v) for v in r.means[:, j]] for j in range(len(r.groups))],
            "n": [[int(v) for v in r.n[:, j]] for j in range(len(r.groups))],
            "d0": _r(r.d0), "alpha": r.settings["alpha"]}


def to_csv(result: dict) -> str:
    """One row per molecule: each group's mean and n, then each contrast's log2 fold change, CI, q, status.
    The methods line heads the file as a comment."""
    buf = io.StringIO()
    buf.write(f"# {result['name']}: {result['methods']}\n")
    w = csv.writer(buf)
    gs = [g["name"] for g in result["groups"]]
    cs = [c["name"] for c in result["contrasts"]]
    w.writerow(["molecule"] + [f"mean {g}" for g in gs] + [f"n {g}" for g in gs]
               + [f"{h} {c}" for c in cs for h in ("log2FC", "CI low", "CI high", "q", "status")])
    for i, m in enumerate(result["molecules"]):
        row = [m] + ["" if result["means"][j][i] is None else result["means"][j][i] for j in range(len(gs))]
        row += [result["n"][j][i] for j in range(len(gs))]
        for k in range(len(cs)):
            lo, hi = result["ci"][k][i]
            row += ["" if v is None else v for v in (result["lfc"][k][i], lo, hi, result["q"][k][i])]
            row.append(result["status"][k][i])
        w.writerow(row)
    return buf.getvalue()


def molecule(result: dict, values: dict, species: str) -> dict:
    """One molecule across a comparison: every sample's value by group (``values``: sample key -> its
    values) and each contrast's figures."""
    if species not in result["molecules"]:
        raise KeyError(species)
    i = result["molecules"].index(species)
    groups = []
    for j, g in enumerate(result["groups"]):
        pts = [{"label": s["label"], "key": s["key"], "value": _r(values.get(s["key"], {}).get(species, np.nan))}
               for s in g["samples"] if s["ok"]]
        groups.append({"name": g["name"], "mean": result["means"][j][i], "n": result["n"][j][i], "samples": pts})
    cons = [{"name": c["name"], "lfc": result["lfc"][k][i], "ci": result["ci"][k][i], "q": result["q"][k][i],
             "status": result["status"][k][i], "call": result["call"][k][i]} for k, c in enumerate(result["contrasts"])]
    return {"molecule": species, "name": result["name"], "methods": result["methods"], "groups": groups,
            "contrasts": cons}
