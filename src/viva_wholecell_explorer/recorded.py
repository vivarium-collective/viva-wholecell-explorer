"""A generation of a lineage, opened from what the run itself kept -- no replay.

A replay re-runs a generation with the Explorer's recorder, which adds what
the ordinary output never has: which process changed each molecule, the order
within a tick, allocator requests and grants, unique-molecule records, and the
checkpoint check that the changes add up. That takes minutes. Most questions
do not need it, so a generation can also be opened straight from its lineage:

* **full history** (``<lineage>/**/history/generation=N/agent_id=...``): every
  bulk molecule's count each tick and every listener -- counts over time,
  metabolism by reaction, uptake and release, reaction rates, expression, the
  whole cell;
* **distilled** (``<lineage>/distilled.pq``): the summary columns it was
  distilled to -- the Recorded data and whole-cell pages.

``RecordedRun`` answers the parts of the ``RunLedger`` interface that need only
that output; everything that needs the recorder reports itself unavailable,
and the page offers the replay. Derived files go under ``<index_dir>/recorded``
(regenerable).
"""
from __future__ import annotations

import json
import re
import os
import tempfile
from pathlib import Path

import numpy as np

from viva_wholecell_explorer import molecule_ids

PREFIX = "recorded:"
# (n_species, n_rows) int64, memory-mapped. int64: water's count (~3e10) overflows int32 and showed
# as a negative number; the file was renamed so a cached int32 copy is rebuilt, not reused.
BULK_FILE = "bulk_counts_i64.npy"
LEGACY_BULK_FILES = ("bulk_counts.npy",)      # the int32 copy BULK_FILE replaced; deleted on sight
# which lineage files the matrix was built from, and when they last changed: a lineage rewritten
# under the same name rebuilds it instead of showing the old counts, and the tidy at start-up
# (housekeeping.tidy) deletes a matrix whose lineage is gone
SOURCE_FILE = "source.json"


def run_name(experiment_id: str, generation: int) -> str:
    return f"{PREFIX}{experiment_id}:{generation}"


def parse_name(name: str) -> "tuple[str, int] | None":
    if not name.startswith(PREFIX):
        return None
    exp, _, g = name[len(PREFIX):].rpartition(":")
    return (exp, int(g)) if exp and g.isdigit() else None


def kept(lineage: Path) -> str:
    """What a lineage kept per tick (lineages.kept): full history, history
    (listeners only), distilled, or saved states only."""
    from viva_wholecell_explorer.lineages import kept as _kept
    return _kept(Path(lineage))


_SHA: dict = {}


def _sim_data_sha(cache_dir: Path) -> "str | None":
    from viva_wholecell_explorer.name_index import file_sha256
    p = cache_dir / "simData.cPickle"
    try:
        key = (str(p), p.stat().st_mtime)
    except OSError:
        return None
    if key not in _SHA:
        _SHA[key] = file_sha256(p)
    return _SHA[key]


def _settings_of(cfg: dict) -> "dict | None":
    """The model settings a run recorded (run_identity.env), as a replay would set them again; None
    when it recorded none."""
    env = (cfg.get("run_identity") or {}).get("env")
    if not isinstance(env, dict):
        return None
    from viva_wholecell_explorer.replays import is_replayable_setting
    return {str(k): str(v) for k, v in sorted(env.items()) if is_replayable_setting(str(k))} or None


class RecordedRun:
    """One generation of a multigen lineage, from its own output."""

    version = 0
    has_order = False
    has_unique = False
    writers: list = []

    def __init__(self, lineage, generation: int, derived_root):
        from viva_wholecell_explorer.lineages import lineage_meta
        self.lineage = Path(lineage).resolve()
        lm = lineage_meta(self.lineage)
        if lm is None:
            raise ValueError(f"{self.lineage}: unrecognised lineage format")
        self.layout = lm["layout"]
        cfg = lm["cfg"]
        gens = {g.get("gen"): g for g in lm["gens"]}
        if generation not in gens:
            raise KeyError(f"{lm['label']} has no generation {generation}")
        g = gens[generation]
        self.generation = generation
        self.ends = g.get("ends")             # whether its output reaches its division (endings.py)
        from viva_wholecell_explorer.anomalies import generation_flags
        # what the lineage's summary says is unusual about this generation, shown on its pages too
        self.gen_flags = generation_flags(list(gens.values()), lm["max_min"]).get(generation, [])
        self.kept = lm["kept"]
        if self.kept == "saved states only":
            raise ValueError(f"{lm['label']} has no per-time-step output (saved states only); replay a generation to view it")
        exp = lm["experiment_id"]
        self.name = run_name(lm["name"], generation)
        self.agent = g.get("agent_id") or "0" * generation
        from viva_wholecell_explorer.replays import resolve_cache
        cache = resolve_cache(cfg.get("cache_dir"), self.lineage, cfg.get("out_dir")) or Path("")
        safe = re.sub(r"[^\w.-]+", "_", lm["name"])
        self.dir = Path(derived_root) / f"{safe}_g{generation}"
        self.dir.mkdir(parents=True, exist_ok=True)
        self.meta = {
            "cache_dir": str(cache) if str(cache) else "",
            "seed": cfg.get("seed", 0),
            "generation": generation,
            "parquet_agent_id": self.agent,
            "parquet_dir": str(self.lineage) if self.kept in ("full history", "history") else None,
            "divided": g.get("divided"),          # None: the output does not say (a sweep's last generation)
            "simulated_s": float(g.get("duration_min") or 0) * 60,
            "length_from": g.get("length_from"),
            "requested_duration_s": float(cfg.get("max_min") or 0) * 60,
            "sim_data_sha256": _sim_data_sha(cache) if str(cache) else None,
            "git_commit": ((cfg.get("run_identity") or {}).get("code") or {}).get("commit"),
            # the model settings it ran with (run_identity.env; a replay sets them again): part of its model
            "settings": _settings_of(cfg),
            "closure": {"verified": None, "checkpoints": []},
            "recorded": {"lineage": str(self.lineage), "experiment_id": lm["name"], "generation": generation,
                         "kept": self.kept, "label": lm["label"], "variant": lm["variant"],
                         "lineage_seed": lm["seed"], "layout": lm["layout"], "experiment": exp},
        }
        t = self.read_history(["global_time"])      # refused here if changed since first read
        from viva_wholecell_explorer.integrity import first_seen
        self.meta["recorded"]["first_seen"] = first_seen(self.lineage)
        self.times = np.asarray(t["global_time"].to_numpy(), dtype=float)
        self.verified_until = float(self.times[-1]) if len(self.times) else 0.0
        self.last_recorded = self.verified_until
        self.bulk_ids: list = []
        self.species_index: dict = {}
        self.repeated_ids: dict = {}
        self._bulk = None
        # a distilled run keeps a few molecules as their own columns (its manifest says which)
        from viva_wholecell_explorer.run_view import column_species
        self.column_of = {sp: col for col, sp in column_species(self.lineage).items()} \
            if self.kept == "distilled" else {}
        self._col_cache: dict = {}
        if self.kept == "full history":
            self._load_bulk()

    # -- the generation's own output -------------------------------------------

    def verify_output(self):
        """Its files still as the Explorer first read them (integrity.check_parquet), or
        ChangedOutput. Cheap: a file's fingerprint is kept until its size or time changes."""
        if self.kept == "distilled":
            from viva_wholecell_explorer.integrity import check_parquet
            check_parquet(self.lineage, [self.lineage / "distilled.pq"])
        else:
            self._files()

    def _files(self):
        from viva_wholecell_explorer.integrity import check_parquet
        from viva_wholecell_explorer.lineages import history_files
        return check_parquet(self.lineage, history_files(self.lineage, self.generation, self.agent))

    def read_history(self, columns):
        import pyarrow as pa
        import pyarrow.compute as pc
        import pyarrow.parquet as pq
        if self.kept in ("full history", "history"):
            files = self._files()
            have = set(pq.read_schema(files[0]).names)
            cols = [c for c in dict.fromkeys(columns) if c in have]
            return pa.concat_tables([pq.read_table(f, columns=cols) for f in files],
                                    promote_options="permissive").sort_by("global_time")
        from viva_wholecell_explorer.integrity import check_parquet
        path = check_parquet(self.lineage, [self.lineage / "distilled.pq"])[0]
        have = set(pq.read_schema(path).names)
        # a study's own distilled table may name its clock "time": read as the runner's global_time
        clock = "time" if "global_time" not in have and "time" in have else None
        want = [clock if (c == "global_time" and clock) else c for c in dict.fromkeys(columns)]
        cols = [c for c in want if c in have]
        t = pq.read_table(path, columns=cols + [c for c in ("generation", "agent_id") if c not in cols and c in have],
                          filters=[("generation", "=", self.generation)])
        if "agent_id" in t.column_names:      # the followed daughter, not the sub-minute stub
            t = t.filter(pc.equal(t["agent_id"], self.agent))
        t = t.select(cols)
        if clock:
            t = t.rename_columns(["global_time" if c == clock else c for c in t.column_names])
        return t.sort_by("global_time")

    def history_schema(self):
        import pyarrow.parquet as pq
        if self.kept in ("full history", "history"):
            return pq.read_schema(self._files()[0])
        from viva_wholecell_explorer.integrity import check_parquet
        return pq.read_schema(check_parquet(self.lineage, [self.lineage / "distilled.pq"])[0])

    def _source_stamp(self) -> dict:
        files = self._files()
        return {"lineage": str(Path(self.lineage).resolve()), "generation": self.generation,
                "files": len(files), "mtime": max((f.stat().st_mtime for f in files), default=0.0)}

    def _load_bulk(self):
        path = self.dir / BULK_FILE
        ids_path = self.dir / "bulk_ids.json"
        src_path = self.dir / SOURCE_FILE
        for old in LEGACY_BULK_FILES:
            (self.dir / old).unlink(missing_ok=True)
        stamp = self._source_stamp()
        try:
            same_source = json.loads(src_path.read_text(encoding="utf-8")) == stamp
        except (OSError, ValueError):
            same_source = False
        if not (same_source and path.exists() and ids_path.exists()):
            from viva_wholecell_explorer.lineages import bulk_ids
            t = self.read_history(["global_time", "bulk__count"])
            ids = bulk_ids(self._files()[0]) or []
            raw = t["bulk__count"].to_numpy(zero_copy_only=False)
            mat = np.zeros((len(ids), len(raw)), dtype=np.int64)
            for r, x in enumerate(raw):
                if x is not None and len(x) == len(ids):
                    mat[:, r] = np.asarray(x, dtype=np.int64)
            fd, tmp = tempfile.mkstemp(dir=self.dir, suffix=".tmp.npy")
            os.close(fd)
            np.save(tmp, mat)
            os.replace(tmp, path)
            fd, tmp = tempfile.mkstemp(dir=self.dir, suffix=".tmp.json")
            os.close(fd)
            Path(tmp).write_text(json.dumps(ids), encoding="utf-8")
            os.replace(tmp, ids_path)
            src_path.write_text(json.dumps(stamp), encoding="utf-8")
        self.bulk_ids = json.loads(ids_path.read_text(encoding="utf-8"))
        self.species_index = molecule_ids.positions(self.bulk_ids)      # an id listed twice has no count
        self.repeated_ids = molecule_ids.repeated(self.bulk_ids)
        self._bulk = np.load(path, mmap_mode="r")

    # -- what RunLedger answers, from the output -------------------------------

    def summary(self) -> dict:
        m = self.meta
        return {
            "name": self.name, "seed": m["seed"], "simulated_s": m["simulated_s"], "length_from": m.get("length_from"),
            "verified_until_s": self.verified_until, "last_recorded_s": self.last_recorded,
            "divided": m["divided"], "ends": self.ends, "n_ticks": len(self.times),
            "sim_data_sha256": m["sim_data_sha256"], "cache_dir": m["cache_dir"],
            "git_commit": m["git_commit"], "created": None,
            "closure_verified": None, "n_checkpoints": 0, "ledger_version": 0,
            "has_order": False, "has_unique": False, "recorded": m["recorded"],
        }

    def bulk_counts(self, species_id: str):
        i = self.species_index.get(species_id)
        if i is not None and self._bulk is not None:
            return np.asarray(self._bulk[i], dtype=np.int64)
        col = self.column_of.get(species_id)
        if col is None:
            return None
        if col not in self._col_cache:
            t = self.read_history(["global_time", col])
            self._col_cache[col] = (np.asarray(t[col].to_numpy(zero_copy_only=False), dtype=np.int64)
                                    if col in t.column_names else None)
        return self._col_cache[col]

    def start_end(self) -> "dict | None":
        """species id -> (count at the first tick, count at the last); None when
        the run kept no molecule counts (distilled)."""
        if self._bulk is None:
            return None
        a, b = np.asarray(self._bulk[:, 0], dtype=float), np.asarray(self._bulk[:, -1], dtype=float)
        return {sid: (float(a[i]), float(b[i])) for sid, i in self.species_index.items()}

    def species(self, species_id: str, **_):
        c = self.bulk_counts(species_id)
        if c is None:
            return None
        return {"species": species_id, "initial": int(c[0]), "final": int(c[-1]),
                "net": int(c[-1] - c[0]), "time": self.times.tolist(), "count": c.tolist(),
                "writers": [], "bins": {"t0": [], "t1": [], "series": []}, "recorded": True,
                "from_column": self.column_of.get(species_id) if species_id not in self.species_index else None}

    # the recorder's views: not in the run's own output
    def partition(self, species_id):
        return []

    def unique(self, utype, **_):
        return None

    def unique_counts(self, utype):
        return None

    def writer_unique(self):
        return {}

    def writer_delta(self, species_id, writer_name):
        return None

    def process(self, path):
        return None


def open_recorded(name: str, lineages: list, derived_root) -> "RecordedRun | None":
    """``lineages``: rows from ``server.discover_lineages``."""
    parsed = parse_name(name)
    if parsed is None:
        return None
    exp, gen = parsed
    row = next((x for x in lineages if x["name"] == exp), None)
    if row is None:
        return None
    return RecordedRun(row["path"], gen, derived_root)
