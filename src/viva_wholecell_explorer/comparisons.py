"""Comparisons of variants (each a set of samples): what they are, where they are kept, and their results.

A comparison names its variants (each a list of samples: a seed's lineage, or one run; ``groups`` in the code,
the saved files and the links), the contrasts to test
(a preset: each variant against a reference, every pair, each against the one before it, or a trend over an
order), how each sample's value is made (``samples.settings``) and the test's settings. It is kept as a small
YAML file -- the recipe, not the results: opening it reads the samples again, and says when one has gone.

``compute`` runs ``stats.compare`` on it; ``auto_groups`` finds the variants the runs on this machine already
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

PRESETS = {"reference": "each variant vs a reference", "pairs": "all pairwise contrasts",
           "steps": "successive contrasts (each variant vs the preceding one)",
           "trend": "linear trend across the ordered variants"}
FILE_VERSION = 1
#: a molecule is tested when its mean reaches this in some variant (a comparison can set its own). Between seeds of one
#: model, molecules at 1-2 copies differed by chance 3 times as often as more abundant ones
MIN_MEAN = 2.0
#: the categories a molecule falls in (``kind_of``), in the order the page lists them; a comparison tests the
#: ones it names (all when it names none)
KINDS = {"proteins": "proteins", "free": "free proteins and complexes (not in larger ones)", "complexes": "complexes", "metabolites": "metabolites", "rnas": "RNAs",
         "other": "other molecules"}


#: tested unless asked for: not the free copies on their own, which fall when a protein or complex is taken up into a larger one
DEFAULT_KINDS = [k for k in KINDS if k != "free"]


def slug(name: str) -> str:
    s = re.sub(r"[^A-Za-z0-9._-]+", "-", str(name or "").strip()).strip("-.")
    if not s:
        raise ValueError("a comparison needs a name")
    return s[:80]


def normalize(spec: dict) -> dict:
    """The comparison, checked: at least two variants with distinct names, each with samples; a known preset
    whose reference or order names those variants. Raises ValueError saying what is wrong."""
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
                raise ValueError(f"a replicate of {gname or 'a variant'} names neither a lineage nor a run")
        if not gname:
            raise ValueError("every variant needs a name")
        if not smp:
            raise ValueError(f"variant {gname!r} has no replicates")
        groups.append({"name": gname, "samples": smp})
    names = [g["name"] for g in groups]
    if len(groups) < 2:
        raise ValueError("a comparison needs at least two variants")
    if len(set(names)) != len(names):
        raise ValueError("two variants have the same name")
    keys = [tuple(sorted(s.items())) for g in groups for s in g["samples"]]
    if len(set(k for k in keys)) != len(keys):
        raise ValueError("a replicate is in more than one variant")
    design = dict(spec.get("design") or {})
    preset = design.get("preset") or "reference"
    if preset not in PRESETS:
        raise ValueError(f"unknown preset {preset!r}")
    out_design = {"preset": preset}
    if preset == "reference":
        ref = design.get("reference") or names[0]
        if ref not in names:
            raise ValueError(f"the reference {ref!r} is not a variant")
        out_design["reference"] = ref
    if preset in ("steps", "trend"):
        order = list(design.get("order") or names)
        if sorted(order) != sorted(names):
            raise ValueError("the order must list every variant once")
        out_design["order"] = order
    st = dict(spec.get("stats") or {})
    try:
        alpha = float(st.get("alpha", 0.05))
        min_lfc = float(st.get("min_lfc", 0.0))
        min_mean = float(st.get("min_mean", MIN_MEAN))
    except (TypeError, ValueError):
        raise ValueError("alpha, min_lfc and min_mean must be numbers") from None
    if not 0 < alpha < 1 or min_lfc < 0 or not 0 < min_mean < float("inf"):
        raise ValueError("alpha must be between 0 and 1, min_lfc at least 0, min_mean above 0")
    props = []
    for k in spec.get("properties") or []:
        k = str(k)
        if not (k.startswith("col:") or k in samples_mod.GEN_PROPERTIES):
            raise ValueError(f"unknown cell property {k!r}")
        if k not in props:
            props.append(k)
    mols = spec.get("molecules")
    if mols is not None:
        mols = [str(k) for k in mols]
        bad = [k for k in mols if k not in KINDS]
        if bad:
            raise ValueError(f"unknown kind of molecule {bad[0]!r}")
        mols = [k for k in KINDS if k in mols]
        if mols == DEFAULT_KINDS:
            mols = None                        # the same as naming none
    return {"name": name, "groups": groups, "design": out_design, "value": samples_mod.settings(spec.get("value")),
            "stats": {"alpha": alpha, "min_lfc": min_lfc, "min_mean": min_mean}, "properties": props, "molecules": mols}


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
            fh.write("# A comparison of variants, kept by the Whole-Cell Explorer: the recipe, not the results.\n")
            yaml.safe_dump({"version": FILE_VERSION, **spec}, fh, sort_keys=False, allow_unicode=True)
        os.replace(tmp, self.folder / f"{s}.yaml")
        return dict(spec, slug=s)

    def delete(self, name: str) -> bool:
        f = self.folder / f"{slug(name)}.yaml"
        if f.exists():
            f.unlink()
            return True
        return False


# -- variants the runs already form --------------------------------------------------------------------------------

SEED_SUFFIX = re.compile(r"(\s*·\s*seed\s*\d+|[_-]?(lineage_)?seed[=_]?\d+|[_-]s\d+)$", re.IGNORECASE)


def auto_groups(lineages: list, seed_set, kept=None) -> list:
    """The seed sets of the lineages on this machine, one variant each (``seed_set(path)`` -> its seeds), named
    after the lineage without its seed (and its study, when it has one); a lineage alone in its set is a variant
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


def properties(spec: dict, used: list, groups_of: list, read_props, labels: "dict | None" = None) -> dict:
    """The cell properties of a comparison: each tested on its own (a t test with its own variance, no
    borrowing across quantities in different units), as a ratio when every value is above 0, else as a
    difference; Benjamini-Hochberg q over every property and contrast. ``read_props(sample, keys)`` -> {key:
    value, key + '!': why not}."""
    keys = spec["properties"]
    if not keys:
        return {"items": [], "methods": ""}
    got = []
    for x in used:
        try:
            got.append(read_props(x, keys))
        except (samples_mod.NotRecorded, ValueError) as e:
            got.append({k + "!": str(e) for k in keys})
    cons = contrasts(spec)
    names = [g["name"] for g in spec["groups"]]
    items, ps = [], []
    for key in keys:
        v = np.array([d.get(key, np.nan) for d in got], dtype=float)
        lab, unit = (labels or {}).get(key, (key.split(":", 1)[1], ""))
        missing = [f"{x.get('label') or sample_key(x)}: {d.get(key + '!', 'not recorded')}"
                   for x, d in zip(used, got) if not np.isfinite(d.get(key, np.nan))]
        item = {"key": key, "label": lab, "unit": unit, "missing": missing or None,
                "samples": [{"group": g, "label": x.get("label") or sample_key(x).split(":", 1)[1],
                             "value": _r(float(val))}
                            for i, (g, x, val) in enumerate(zip(groups_of, used, v)) if np.isfinite(val)]}
        ok = v[np.isfinite(v)]
        present = {g for g, val in zip(groups_of, v) if np.isfinite(val)}
        if not ok.size or any(g not in present for g in names):
            item.update(scale=None, contrasts=[], groups=[{"name": g, "n": sum(1 for gg, val in zip(groups_of, v)
                                                                               if gg == g and np.isfinite(val))}
                                                          for g in names])
            items.append(item)
            continue
        ratio = bool(np.all(ok > 0))
        r = stats.compare(v[:, None], groups_of, cons, [key], pseudo=0.0, min_mean=None, log=ratio, moderate=False,
                          alpha=spec["stats"]["alpha"])
        sd = {}
        for j, g in enumerate(r.groups):
            vals = v[[gg == g for gg in groups_of]]
            vals = vals[np.isfinite(vals)]
            sd[g] = float(vals.std(ddof=1)) if vals.size > 1 else None
        item.update(scale="ratio" if ratio else "difference",
                    groups=[{"name": g, "mean": _r(r.means[0, j]), "sd": _r(sd[g]) if sd[g] is not None else None,
                             "n": int(r.n[0, j])} for j, g in enumerate(r.groups)], contrasts=[])
        for k, c in enumerate(r.contrasts):
            est, lo, hi = r.lfc[0, k], r.ci[0][0, k], r.ci[1][0, k]
            if ratio:
                est, lo, hi = 2 ** est, 2 ** lo, 2 ** hi
            item["contrasts"].append({"name": c, "estimate": _r(est), "ci": [_r(lo), _r(hi)],
                                      "p": _r(r.p[0, k], 3), "status": str(r.status[0, k])})
            ps.append(r.p[0, k] if r.status[0, k] == stats.TESTED else np.nan)
        items.append(item)
    q = stats.bh(np.array(ps, dtype=float)) if ps else np.array([])
    i = 0
    for item in items:
        for c in item["contrasts"]:
            c["q"] = _r(q[i], 3) if np.isfinite(q[i]) else None
            c["called"] = bool(c["q"] is not None and c["q"] < spec["stats"]["alpha"])
            i += 1
    meth = ("Cell properties: Student's t-test per property (no variance shared across properties); log2 ratio "
            "(ratio of geometric means) when every value is above 0, otherwise difference of means; "
            "Benjamini-Hochberg across properties and contrasts; no volume normalisation.")
    n_tests = int(np.sum(np.isfinite(np.array(ps, dtype=float)))) if ps else 0
    rows = [["Test", "Student's t-test (pooled residual variance per property; no moderation)"],
            ["Scale", "log2 ratio, shown as a ratio of geometric means, when every value is above 0; "
                      "otherwise difference of means, in the property's unit"],
            ["Confidence intervals", "95%, t distribution"],
            ["Multiple testing", f"Benjamini–Hochberg over {n_tests:,} property-contrasts; "
                                 f"significant at q < {spec['stats']['alpha']:g}"],
            ["Normalisation", "None (values as recorded)"]]
    return {"items": items, "methods": meth, "rows": rows}


def compute(spec: dict, read, read_props=None, labels: "dict | None" = None, kind_of=None, notes=()) -> dict:
    """The comparison's results. ``read(sample) -> {species: value}`` reads one sample (raises
    ``samples.NotRecorded`` or ValueError to say it cannot); such a sample is left out and listed.
    ``read_props(sample, keys)`` reads its cell properties (``properties``). ``notes``: [label, text] of what was done
    to the values before they came here, for the methods."""
    spec = normalize(spec)
    vals, groups_of, used, labels_of = [], [], [], []
    report = []
    for g in spec["groups"]:
        rows = []
        for x in g["samples"]:
            try:
                v = read(x)
                vals.append(v)
                groups_of.append(g["name"])
                labels_of.append(x.get("label") or sample_key(x).split(":", 1)[1])
                rows.append({"key": sample_key(x), "label": x.get("label") or sample_key(x).split(":", 1)[1],
                             "ok": True, "molecules": len(v),
                             "incomplete": samples_mod.incomplete_gens(x["lineage"], spec["value"]) if x.get("lineage") else [],
                             "unchecked": samples_mod.unchecked_gens(x["lineage"], spec["value"]) if x.get("lineage") else [],
                             "told": samples_mod.told_lengths(x["lineage"], spec["value"]) if x.get("lineage") else []})
                used.append(x)
            except (samples_mod.NotRecorded, ValueError, FileNotFoundError) as e:
                rows.append({"key": sample_key(x), "label": x.get("label") or sample_key(x).split(":", 1)[1],
                             "ok": False, "problem": str(e)})
        report.append({"name": g["name"], "samples": rows, "n": sum(r["ok"] for r in rows)})
    empty = [g["name"] for g in report if not g["n"]]
    if empty:
        why = dict.fromkeys(r["problem"] for g in report if not g["n"] for r in g["samples"])      # each reason once
        raise ValueError(f"no replicate of {', '.join(empty)} could be read" + (f": {'; '.join(why)}" if why else ""))
    ids = sorted(set().union(*vals))
    kinds = [kind_of(m) for m in ids] if kind_of is not None else None
    if kinds is not None:                                           # only the kinds of molecule asked for
        keep = [i for i, k in enumerate(kinds) if k in (spec["molecules"] or DEFAULT_KINDS)]
        ids, kinds = [ids[i] for i in keep], [kinds[i] for i in keep]
    if not ids:
        raise ValueError("no molecule of the kinds asked for was recorded by these replicates")
    x = np.array([[v.get(s, np.nan) for s in ids] for v in vals], dtype=float)
    for row, n in zip((s for g in report for s in g["samples"] if s["ok"]), np.isfinite(x).sum(axis=1)):
        row["molecules"] = int(n)                # of those compared
    cons = contrasts(spec)
    r = stats.compare(x, groups_of, cons, ids, alpha=spec["stats"]["alpha"], min_lfc=spec["stats"]["min_lfc"],
                      min_mean=spec["stats"]["min_mean"], test_on_off=True)          # appearing or disappearing altogether is a difference like any other
    calls, differs = r.called(), differing(r)
    out_contrasts = []
    for k, c in enumerate(r.contrasts):
        st = r.status[:, k]
        out_contrasts.append({"name": c, "weights": cons[c], "tested": int(np.sum(st == stats.TESTED)),
                              "up": int(np.sum(calls[:, k] > 0)), "down": int(np.sum(calls[:, k] < 0)),
                              "on_off": int(np.sum(r.on_off[:, k])),
                              "on_off_untested": int(np.sum(r.on_off[:, k] & (st == stats.NO_VARIANCE))), "too_rare": int(np.sum(st == stats.TOO_RARE)),
                              "not_tested": int(np.sum(st == stats.NO_VARIANCE)), "missing": int(np.sum(st == stats.MISSING))})
    runs = not any(x.get("lineage") for x in used)
    mixed = not runs and any(x.get("run") for x in used)      # the generations window applies to the lineages only
    value = samples_mod.describe(spec["value"], runs, mixed)
    which = ("every molecule recorded" if spec["molecules"] is None
             else "only " + ", ".join(KINDS[k] for k in spec["molecules"]))
    design = spec["design"]
    ref = {"reference": f"{design.get('reference')} (fold change = variant ÷ reference)",
           "pairs": "The second variant of each contrast (fold change = first ÷ second)",
           "steps": "The variant before it in the order (fold change = variant ÷ the one before)"}.get(design["preset"])
    methods = (f"Molecules: {which} ({len(ids):,}). Value per replicate: {value}. Variants: "
               + ", ".join(f"{g['name']} (n={g['n']})" for g in report)
               + f". Contrasts: {PRESETS[spec['design']['preset']]}." + (f" Reference: {ref}." if ref else "")
               + f" Test on log2(value + {r.settings['pseudo']:g}): "
               + f"{r.test()}. Abundance threshold: not tested if the mean is below {r.settings['min_mean']:g} in every "
               + f"variant. Significant at Benjamini-Hochberg q < {r.settings['alpha']:g}."
               + "".join(f" {a}: {b}." for a, b in notes))
    con = {"reference": f"Each variant vs {design.get('reference')}", "pairs": "Every pair of variants",
           "steps": "Each variant vs the one before it", "trend": "Linear trend over the variants in order"}
    test = r.test_rows()
    unit = "counts/µm³" if spec["value"]["per"] == "um3" else "counts per cell"
    tested = any(c["tested"] for c in out_contrasts)
    left, unsure, told = (sum(len(s.get(k) or []) for g in report for s in g["samples"]) for k in ("incomplete", "unchecked", "told"))
    methods_rows = [
        *([["Reference", ref]] if ref else []),                          # a trend has none
        ["Replicates", " vs ".join(f"{g['name']} (n = {g['n']})" for g in report)],
        ["Molecules", ("All recorded molecules" if spec["molecules"] is None
                       else ", ".join(KINDS[k] for k in spec["molecules"]).capitalize()) + f" ({len(ids):,})"],
        ["Value per replicate", samples_mod.describe_brief(spec["value"], runs, mixed)],
        *([list(n) for n in notes]),
        *([["Generations", ("All recorded, including incomplete" if spec["value"]["incomplete"] else
            "Complete only (division recorded)" + (f"; {left} incomplete excluded" if left else "")
            + (f"; {unsure} could not be checked for missing output at the end" if unsure else ""))
            + (f"; {told} generation time{'s' if told > 1 else ''} from the run's summary, not the recorded steps" if told else "")]]
          if any(x.get("lineage") for x in used) else []),
        ["Contrasts", con[design["preset"]]],
        *([["Scale", f"log2(value + {r.settings['pseudo']:g}), pseudocount {r.settings['pseudo']:g}"],
           ["Abundance threshold", f"Not tested if the mean is below {r.settings['min_mean']:g} "
                                   f"({unit}) in every variant"],
           ["Present in one variant only", "◆ tested like the others; ◇ not tested, where the variant that has it has one replicate"],
           ["Confidence intervals", f"{100 * r.settings.get('conf', 0.95):g}%, t distribution"]]
          if tested else []),
        *test,
    ]
    props = properties(spec, used, groups_of, read_props, labels) if read_props is not None else {"items": [], "methods": ""}
    y = np.log2(x + r.settings["pseudo"])
    smp = [{"label": lb, "group": g} for lb, g in zip(labels_of, groups_of)]
    return {"name": spec["name"], "spec": spec, "methods": methods, "methods_rows": methods_rows,
            "groups": report, "contrasts": out_contrasts,
            "properties": props["items"], "properties_methods": props["methods"],
            "properties_methods_rows": props.get("rows"),
            "molecules": ids, "kinds": kinds, "kind_labels": KINDS,
            "lfc": [[_r(v) for v in r.lfc[:, k]] for k in range(len(r.contrasts))],
            "q": [[_r(v, 3) for v in r.q[:, k]] for k in range(len(r.contrasts))],
            "ci": [[[_r(a), _r(b)] for a, b in zip(r.ci[0][:, k], r.ci[1][:, k])] for k in range(len(r.contrasts))],
            "status": [[str(s) for s in r.status[:, k]] for k in range(len(r.contrasts))],
            "on_off": [[int(i) for i in np.flatnonzero(r.on_off[:, k])] for k in range(len(r.contrasts))],
            "call": [[int(c) for c in calls[:, k]] for k in range(len(r.contrasts))],
            "differs": [[int(c) for c in differs[:, k]] for k in range(len(r.contrasts))],
            "means": [[_r(v, 12) for v in r.means[:, j]] for j in range(len(r.groups))],
            "n": [[int(v) for v in r.n[:, j]] for j in range(len(r.groups))],
            "d0": _r(r.d0), "alpha": r.settings["alpha"], "min_mean": r.settings["min_mean"],
            # the raw p-values (their histogram says whether the test behaves), and the called molecules'
            # values in every sample
            "p": [[_r(v, 4) for v in r.p[:, k]] for k in range(len(r.contrasts))],
            "samples": smp, "heat": heat(y, r, differs, groups_of, spec["design"].get("reference"))}




def differing(r) -> np.ndarray:
    """Molecules × contrasts: +1 increased, -1 decreased, 0 not shown as different. The one rule the plots, the
    table and Compare with's marks all follow: called by the test; or, where it could not be tested, at least
    2-fold apart -- when nothing could be tested, any molecule; else only one present in one variant alone (◇)."""
    calls = r.called()
    apart = (r.status == stats.NO_VARIANCE) & (np.abs(np.where(np.isfinite(r.lfc), r.lfc, 0.0)) >= 1)
    if np.any(r.status == stats.TESTED):
        apart &= r.on_off
    return np.where(calls != 0, calls, np.where(apart, np.sign(np.where(apart, r.lfc, 0.0)), 0)).astype(int)


def heat(y: np.ndarray, r, differs: np.ndarray, groups_of: list, reference: "str | None" = None) -> "dict | None":
    """Every molecule that differs (``differing``) in every sample: its log2 fold change against the reference
    variant's mean (with no reference, against its mean over every sample); None where a sample did not record
    it. In order of q: the page filters, ranks and clusters the rows. ``y`` is samples × molecules, log2."""
    shown = np.any(differs != 0, axis=1)
    q = np.where(np.isfinite(r.q), r.q, 2.0).min(axis=1)
    rows = [i for i in np.argsort(q, kind="stable") if shown[i]]
    if not rows:
        return None
    m = y[:, rows].T                                    # molecules × samples
    ref = np.array([g == reference for g in groups_of]) if reference is not None else np.zeros(len(groups_of), bool)
    of = m[:, ref] if ref.any() else m
    seen = np.isfinite(of)
    n = seen.sum(axis=1, keepdims=True)
    base = np.where(n > 0, np.where(seen, of, 0.0).sum(axis=1, keepdims=True) / np.maximum(n, 1), np.nan)
    lfc = m - base
    return {"rows": [int(i) for i in rows], "lfc": [[_r(v, 3) for v in row] for row in lfc],
            "log2": [[_r(v, 3) for v in row] for row in m], "against": reference if ref.any() else None}


def to_csv(result: dict) -> str:
    """One row per molecule: each variant's mean and n, then each contrast's log2 fold change, CI, q, status.
    The methods line heads the file as a comment."""
    buf = io.StringIO()
    buf.write(f"# {result['name']}: {result['methods']}\n")
    unit = "counts/um3" if (result.get("spec") or {}).get("value", {}).get("per") == "um3" else "counts per cell"
    buf.write(f"# columns: mean, {unit}; n, replicates; log2FC, log2 fold change of (value + 1); CI low/high, 95% "
              f"confidence interval of log2FC (t distribution); q, Benjamini-Hochberg adjusted p-value; status: "
              f"tested, too rare (below abundance threshold), missing (not "
              f"recorded), not tested (no replicate variance); one variant only, yes where a side has 0 in every replicate\n")
    w = csv.writer(buf)
    gs = [g["name"] for g in result["groups"]]
    cs = [c["name"] for c in result["contrasts"]]
    w.writerow(["molecule"] + [f"mean {g}" for g in gs] + [f"n {g}" for g in gs]
               + [f"{h} {c}" for c in cs for h in ("log2FC", "CI low", "CI high", "q", "status", "one variant only")])
    only = [set(x) for x in result.get("on_off") or [[]] * len(cs)]
    for i, m in enumerate(result["molecules"]):
        row = [m] + ["" if result["means"][j][i] is None else result["means"][j][i] for j in range(len(gs))]
        row += [result["n"][j][i] for j in range(len(gs))]
        for k in range(len(cs)):
            lo, hi = result["ci"][k][i]
            row += ["" if v is None else v for v in (result["lfc"][k][i], lo, hi, result["q"][k][i])]
            row += [result["status"][k][i], "yes" if i in only[k] else ""]
        w.writerow(row)
    if result.get("properties"):
        buf.write(f"# cell properties: {result.get('properties_methods', '')}\n")
        w.writerow(["property", "unit", "scale"] + [f"mean {g}" for g in gs] + [f"n {g}" for g in gs]
                   + [f"{h} {c}" for c in cs for h in ("estimate", "CI low", "CI high", "q")])
        for p in result["properties"]:
            by = {g["name"]: g for g in p.get("groups") or []}
            cby = {c["name"]: c for c in p.get("contrasts") or []}
            row = [p["key"], p["unit"], p.get("scale") or "not compared"]
            row += ["" if by.get(g, {}).get("mean") is None else by[g]["mean"] for g in gs]
            row += [by.get(g, {}).get("n", "") for g in gs]
            for c in cs:
                x = cby.get(c) or {}
                ci = x.get("ci") or [None, None]
                row += ["" if v is None else v for v in (x.get("estimate"), ci[0], ci[1], x.get("q"))]
            w.writerow(row)
    return buf.getvalue()


def molecule(result: dict, values: dict, species: str) -> dict:
    """One molecule across a comparison: every sample's value by variant (``values``: sample key -> its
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
