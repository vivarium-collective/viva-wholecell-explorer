"""What a lineage is, for any multigeneration output the Explorer can read.

Two layouts are recognised:

* **runner** -- ``scripts/run_condition_multigen_parquet.py``: a folder with a
  ``<id>_summary.json`` (its config, every generation's length and division
  mass, saved states in ``gen_dills/``) and either its parquet history or a
  ``distilled.pq``. One variant, one seed. Replayable where states were saved.
* **workflow** -- ``v2ecoli-workflow`` (and vEcoli-style) parquet output:
  ``history/experiment_id=X/variant=V/lineage_seed=S/generation=G/agent_id=A/*.pq``,
  with no summary, possibly several variants and seeds in one folder. Each
  (experiment, variant, seed) is its own lineage, identified by that
  ``lineage_seed=S`` folder; its generations, followed cell (agent ``"0"*G``,
  the cell the lineage continues from), lengths and division masses are read
  from the data. The cache it used is not recorded there.

Everything that needs a lineage's generations, files or label asks here.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

#: the recorded column a generation's dry mass is read from, here and where its end is checked (endings.py)
DRY_MASS = "listeners__mass__dry_mass"
_PART = re.compile(r"^(experiment_id|variant|lineage_seed|generation|agent_id)=(.*)$")


def _parts(p: Path) -> dict:
    out = {}
    for x in p.parts:
        m = _PART.match(x)
        if m:
            out[m.group(1)] = m.group(2)
    return out


def is_workflow_lineage(d: Path) -> bool:
    d = Path(d)
    return d.name.startswith("lineage_seed=") and d.parent.name.startswith("variant=") \
        and d.parent.parent.name.startswith("experiment_id=") and d.parent.parent.parent.name == "history"


def summary_of(d: Path) -> "Path | None":
    """A runner's summary (``<id>_summary.json``); not the one a distilling tool writes beside its
    ``distilled.pq`` (``distilled_summary.json``), which describes the distilled output instead."""
    if not Path(d).is_dir():
        return None
    return next((f for f in Path(d).glob("*_summary.json") if f.name != "distilled_summary.json"), None)


def workflow_lineages_in(folder: Path) -> list:
    """Every workflow lineage (lineage_seed=S folder) under ``folder``, skipping
    runner lineages' own history (they have a summary)."""
    folder = Path(folder)
    if not folder.is_dir():
        return []
    found = []
    for pattern in ("history/experiment_id=*/variant=*/lineage_seed=*",
                    "*/history/experiment_id=*/variant=*/lineage_seed=*"):
        for d in folder.glob(pattern):
            if d.is_dir() and is_workflow_lineage(d):
                found.append(d.resolve())
    return sorted(set(found))


def find_lineages(root: Path) -> list:
    """Lineage folders under ``root``: runner folders (``*/<id>_summary.json``)
    and the workflow lineages in folders that have no summary."""
    root = Path(root)
    out = []
    if not root.is_dir():
        return out
    for sub in sorted(p for p in root.iterdir() if p.is_dir()):
        if summary_of(sub) is not None or (sub / "distilled.pq").exists():   # a runner's, or distilled output alone
            out.append(sub.resolve())
        else:
            out += workflow_lineages_in(sub)
    return out


def history_files(d: Path, generation: "int | None" = None, agent: "str | None" = None) -> list:
    """The per-tick parquet files of a lineage (one generation's cell, if given)."""
    d = Path(d)
    files = []
    for f in d.rglob("*.pq"):
        if "history" not in f.parts and not is_workflow_lineage(d):
            continue
        p = _parts(f)
        if "generation" not in p:
            continue
        if generation is not None and p.get("generation") != str(generation):
            continue
        if agent is not None and p.get("agent_id") != agent:
            continue
        files.append(f)
    return sorted(files)


_META_CACHE: dict = {}


def lineage_meta(d) -> "dict | None":
    """A lineage's identity and generations, whichever layout; None if ``d`` is
    not a lineage. ``gens``: [{gen, agent_id, duration_min, divided,
    final_dry_mass_fg, wall_seconds, ends, length_from}]; ``length_from``: "summary" where the length is the
    runner's, not the recorded steps' (``_with_length``); ``ends``: whether a divided generation's output
    reaches its division (endings.py)."""
    d = Path(d).resolve()
    if not d.is_dir():
        return None
    summ = summary_of(d)
    if summ is not None:
        try:
            sj = json.loads(summ.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            sj = {}
        cfg = sj.get("run_config") or {}
        exp = cfg.get("experiment_id", d.name)
        how = kept(d, "runner")
        return {"layout": "runner", "path": str(d), "name": exp, "experiment_id": exp, "label": exp,
                "variant": None, "seed": cfg.get("seed"), "cfg": cfg, "summary": sj,
                "gens": _with_ends(d, summ, how, [g for g in sj.get("gens") or [] if isinstance(g, dict)]),
                "max_min": cfg.get("max_min"), "cache_dir": cfg.get("cache_dir"), "out_dir": cfg.get("out_dir"),
                "perturbations": cfg.get("perturbations") or {}, "kept": how}
    if not is_workflow_lineage(d):
        # a distilled output with no summary (e.g. distilled from a workflow run): its own
        # distilled.pq says which generations and cells it kept
        return _distilled_meta(d) if (d / "distilled.pq").exists() else None
    key = (str(d), max((f.stat().st_mtime for f in d.glob("generation=*")), default=0))
    if key in _META_CACHE:
        return _META_CACHE[key]
    p = _parts(d / "x")
    exp, var, seed = p.get("experiment_id", d.name), p.get("variant"), p.get("lineage_seed")
    gens = _workflow_gens(d)
    meta = {"layout": "workflow", "path": str(d), "name": f"{exp}/v{var}s{seed}", "experiment_id": exp,
            "label": f"{exp} · variant {var} · seed {seed}", "variant": int(var) if str(var).isdigit() else var,
            "seed": int(seed) if str(seed).isdigit() else seed, "cfg": {"experiment_id": exp, "seed": seed},
            "summary": {}, "gens": gens, "max_min": None, "cache_dir": None, "out_dir": None,
            "perturbations": {}, "kept": kept(d, "workflow"),
            # converted from another emitter's store (stores.py): which one, so pages can say so
            "converted_from": _converted_from(d)}
    _META_CACHE[key] = meta
    return meta


_STORE_PATH = re.compile(r"^[A-Za-z_]\w*(\.[A-Za-z_]\w*)+$")      # a recorded path joined by dots: a.b.c
_FILE_CACHE: dict = {}


def is_lineage_file(f) -> bool:
    """Whether one parquet file is a whole lineage on its own (a distilled table kept as a file, not
    as a folder's ``distilled.pq``): it has a ``generation`` column, a clock (``global_time``, or a study's
    own ``time``) and recorded store paths (``a__b__c`` as the Explorer names them, or the same path joined
    by dots, ``a.b.c``). A table of hand-named columns (a bare ``c``) is not: nothing says which recorded
    value each one is. A file inside a parquet history (``generation=G/...``) is one tick range
    of a lineage, not a lineage."""
    f = Path(f)
    if not f.is_file() or f.suffix not in (".parquet", ".pq") or f.name == "distilled.pq" \
            or any("=" in x for x in f.parts):
        return False
    key = (str(f.resolve()), f.stat().st_mtime)
    if key not in _FILE_CACHE:
        import pyarrow.parquet as pq
        try:
            names = set(pq.read_schema(f).names)
        except Exception:                          # noqa: BLE001 -- not a parquet file we can read
            names = set()
        _FILE_CACHE[key] = "generation" in names and bool({"global_time", "time"} & names) and any(
            "__" in n or _STORE_PATH.match(n) for n in names)
    return _FILE_CACHE[key]


def lineage_files_in(folder) -> list:
    """The single-file lineages directly in ``folder`` (``is_lineage_file``)."""
    folder = Path(folder)
    if not folder.is_dir():
        return []
    return sorted(f.resolve() for f in folder.iterdir() if is_lineage_file(f))


def _converted_from(d: Path) -> "str | None":
    try:
        return json.loads((Path(d) / ".converted_from").read_text(encoding="utf-8")).get("source")
    except (OSError, ValueError):
        return None


# every read of a lineage's data files goes through integrity.check_parquet: data the Explorer
# already read for a run is shown only as it was then (integrity.py)
from viva_wholecell_explorer.integrity import ChangedOutput, check_parquet  # noqa: E402,F401


def _with_ends(d: Path, summary: Path, how: str, gens: list) -> list:
    """A runner's generations, each divided one with where its output ends (``ends``, endings.py): the summary says
    a generation divided whether or not its output still reaches that far."""
    from viva_wholecell_explorer import endings
    table = d / "distilled.pq"
    try:
        key = ("ends", str(d), how, summary.stat().st_mtime, table.stat().st_mtime if how == "distilled" else None)
        if key not in _META_CACHE:
            rows = [dict(g, final_dry_mass_recorded=g.get("final_dry_mass_fg")) for g in gens]
            if how == "distilled":
                _META_CACHE[key] = endings.of_table(rows, table, DRY_MASS)
            elif how == "saved states only":
                _META_CACHE[key] = {}
            else:
                files: dict = {}
                for f in history_files(d):
                    p = _parts(f)
                    files.setdefault((int(p["generation"]), p.get("agent_id", "")), []).append(f)
                _META_CACHE[key] = endings.of_files(rows, files, DRY_MASS)
        ends = _META_CACHE[key]
    except (OSError, ValueError):                # output being written or unreadable: its own pages say so
        ends = {}
    return [_with_length(g, ends.get(g.get("gen"))) for g in gens]


def _with_length(g: dict, ends: "dict | None") -> dict:
    """A summary's generation, its length from its own recorded steps where those reach its division. A runner may
    count time in longer pieces than a step, so its length can be longer than the cell's. Where the steps do not
    reach the division, or nothing shows that they do, the summary's length is kept; ``length_from`` says which."""
    whole = bool(ends) and ends.get("state") == "complete"
    out = dict(g, length_from="steps" if whole else "summary")
    if whole:
        out["duration_min"] = ends["end_s"] / 60
    return dict(out, ends=ends) if ends else out


def _distilled_meta(d: Path) -> "dict | None":
    """A lineage from a distilled.pq alone (no summary): generations, the
    followed cell of each (agent ``"0"*gen`` if present, else the one with
    most rows), lengths and division masses from the table itself; the cache
    from distilled_manifest.json when it names one. Not replayable (no saved
    states)."""
    import numpy as np
    import pyarrow.compute as pc
    import pyarrow.parquet as pq
    path = d / "distilled.pq"
    key = ("distilled", str(d), path.stat().st_mtime)
    if key in _META_CACHE:
        return _META_CACHE[key]
    names = set(pq.read_schema(path).names)
    clock = "global_time" if "global_time" in names else "time"     # a runner's clock, or a study's own table's
    if not {"generation", clock} <= names:
        return None
    cols = ["generation", clock] + [c for c in ("agent_id", DRY_MASS) if c in names]
    t = pq.read_table(path, columns=cols)
    if clock != "global_time":
        t = t.rename_columns(["global_time" if c == clock else c for c in t.column_names])
    present = sorted(int(g) for g in set(t["generation"].to_pylist()) if g is not None)
    gens = []
    for g in present:
        sub = t.filter(pc.equal(t["generation"], g))
        agent = None
        if "agent_id" in sub.column_names:
            counts: dict = {}
            for a in sub["agent_id"].to_pylist():
                counts[a] = counts.get(a, 0) + 1
            agent = "0" * g if "0" * g in counts else max(counts, key=counts.get)
            sub = sub.filter(pc.equal(sub["agent_id"], agent))
        tt = np.asarray(sub["global_time"].to_numpy(zero_copy_only=False), dtype=float)
        mass = None
        if DRY_MASS in sub.column_names and len(tt):
            mv = np.asarray(sub[DRY_MASS].to_numpy(zero_copy_only=False), dtype=float)
            mass = float(mv[int(np.argmax(tt))])
        gens.append({"gen": g, "agent_id": agent,
                     "duration_min": float(tt.max() - tt.min()) / 60 if len(tt) else 0.0,
                     # it divided if the next generation was kept; the last one's output does not say
                     "divided": True if (g + 1) in present else None,
                     "final_dry_mass_fg": mass, "wall_seconds": None})
    from viva_wholecell_explorer import endings
    ends = endings.of_table(gens, path, DRY_MASS)
    gens = [dict(g, ends=ends.get(g["gen"])) for g in gens]
    try:
        man = json.loads((d / "distilled_manifest.json").read_text(encoding="utf-8"))
    except (OSError, ValueError):
        man = {}
    src = _converted_from(d)
    # a single-file lineage, read through a folder of the Explorer's own: named as its file is
    name = Path(src).stem if src and Path(src).suffix in (".parquet", ".pq") else d.name
    cache = man.get("cache_dir") or kept_build(d)
    meta = {"layout": "distilled", "path": str(d), "name": name, "experiment_id": name, "label": name,
            "variant": None, "seed": None, "cfg": {"experiment_id": name, "cache_dir": cache, "seed": None},
            "summary": {}, "gens": gens, "max_min": None, "cache_dir": cache,
            "out_dir": None, "perturbations": {}, "kept": "distilled",
            "converted_from": src}
    _META_CACHE[key] = meta
    return meta


def kept_build(d: Path) -> "str | None":
    """The model build a run kept beside its output (a workflow keeps the build it ran with in the run's
    folder): the folder of a build file, as the model families declare theirs (FAMILY_INFO ``build_file``),
    one or two levels down; None when it kept none, or more than one (then which one it ran is not known)."""
    from viva_wholecell_explorer_builders import FAMILY_INFO
    names = {i["build_file"] for i in FAMILY_INFO.values() if i.get("build_file")}
    found = sorted({f.parent.resolve() for n in names for f in list(d.glob(f"*/{n}")) + list(d.glob(f"*/*/{n}"))})
    return str(found[0]) if len(found) == 1 else None


def _workflow_gens(d: Path) -> list:
    import numpy as np
    import pyarrow.parquet as pq
    by_gen: dict = {}
    for f in history_files(d):
        p = _parts(f)
        by_gen.setdefault(int(p["generation"]), {}).setdefault(p.get("agent_id", ""), []).append(f)
    gens = []
    present = sorted(by_gen)
    for g in present:
        agents = by_gen[g]
        # the followed cell: "0"*g (the lineage continues from it), else the one with most output
        followed = "0" * g if "0" * g in agents else max(agents, key=lambda a: len(agents[a]))
        times, mass = [], None
        for f in agents[followed]:
            names = set(pq.read_schema(f).names)
            cols = ["global_time"] + ([DRY_MASS] if DRY_MASS in names else [])
            t = pq.read_table(f, columns=cols)
            times.append(np.asarray(t["global_time"].to_numpy(), dtype=float))
            if DRY_MASS in t.column_names:
                tt = times[-1]
                if len(tt) and (mass is None or tt.max() >= mass[0]):
                    mass = (float(tt.max()), float(t[DRY_MASS].to_numpy()[int(tt.argmax())]))
        allt = np.concatenate(times) if times else np.array([0.0])
        gens.append({"gen": g, "agent_id": followed,
                     "duration_min": float(allt.max() - allt.min()) / 60 if len(allt) else 0.0,
                     # it divided if its daughters' generation exists; the last one's output does not
                     # say (the sweep stopped there), so that is unknown -- not a failure to divide
                     "divided": True if (g + 1) in by_gen else (None if g == present[-1] else False),
                     "final_dry_mass_fg": mass[1] if mass else None, "wall_seconds": None,
                     "siblings": sorted(a for a in agents if a != followed)})
    from viva_wholecell_explorer import endings
    ends = endings.of_files(gens, {(g, a): fs for g, x in by_gen.items() for a, fs in x.items()}, DRY_MASS)
    return [dict(g, ends=ends.get(g["gen"])) for g in gens]


def kept(d: Path, layout: "str | None" = None) -> str:
    """What a lineage kept per tick: "full history" (every molecule's count),
    "history" (listeners only), "distilled", or "saved states only"."""
    import pyarrow.parquet as pq
    d = Path(d)
    if layout == "workflow" or is_workflow_lineage(d):
        files = history_files(d)
    else:
        files = [f for f in d.glob("**/history/**/*.pq")][:1]
        if not files and (d / "distilled.pq").exists():
            return "distilled"
    if not files:
        return "distilled" if (d / "distilled.pq").exists() else "saved states only"
    return "full history" if "bulk__count" in pq.read_schema(files[0]).names else "history"


def _has_output(d: Path, meta: dict) -> bool:
    """Whether a lineage folder holds something to open: recorded history, a distilled table, or
    saved states to replay from. A runner folder whose history was deleted after distilling
    elsewhere keeps only its summary: listed, it would open onto nothing."""
    return (meta.get("kept") != "saved states only") or any(d.glob("gen_dills/*.dill"))


def container_lineages(folder: Path) -> list:
    """For a folder that is not itself a lineage: the lineages inside it. The workflow lineages
    under it (``workflow_lineages_in``), and its direct subfolders that are lineages of any other
    layout with something to open: a runner's ``<id>_summary.json`` folder, or a distilled
    ``distilled.pq`` folder. So a study's ``out_dir`` can name a folder of a group's runs."""
    folder = Path(folder)
    if lineage_meta(folder) is not None:
        return []
    found = {str(p): p for p in workflow_lineages_in(folder)}
    if folder.is_dir():
        for d in sorted(x for x in folder.iterdir() if x.is_dir()):
            meta = lineage_meta(d)
            if meta is not None and meta.get("layout") != "workflow" and _has_output(d, meta):
                found.setdefault(str(d.resolve()), d.resolve())
    return [{"path": str(p), "label": (lineage_meta(p) or {}).get("label", p.name)}
            for p in sorted(found.values())]


_BULK_IDS: dict = {}


def bulk_ids(history_file) -> "list | None":
    """The bulk molecule ids a history file's counts (``bulk__count``) are listed by. v2ecoli writes
    them on each row (``bulk__id``); vEcoli writes them once, in the run's configuration
    (``output_metadata__bulk`` of the matching ``configuration/.../config.pq``). None: not found."""
    import pyarrow.parquet as pq
    f = Path(history_file)
    if "bulk__id" in pq.read_schema(f).names:
        return [str(x) for x in pq.read_table(f, columns=["bulk__id"])["bulk__id"][0].values.to_pylist()]
    parts = f.parts
    if "history" not in parts:
        return None
    i = len(parts) - 1 - parts[::-1].index("history")
    config = Path(*parts[:i], "configuration", *parts[i + 1:-1], "config.pq")
    if str(config) not in _BULK_IDS:
        ids = None
        if config.exists() and "output_metadata__bulk" in pq.read_schema(config).names:
            col = pq.read_table(config, columns=["output_metadata__bulk"])["output_metadata__bulk"]
            ids = [str(x) for x in (col[0].as_py() or [])] or None
        _BULK_IDS[str(config)] = ids
    return _BULK_IDS[str(config)]
