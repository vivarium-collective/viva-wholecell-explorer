"""The raw values of study 1's recordings, read without any part of the Explorer. Run with the v2ecoli environment's Python."""
import csv
import glob
import json
import pickle
import re
import sys
from pathlib import Path

import numpy as np

REL = 1e-6


def plan() -> dict:
    """plan.yaml, with what a later round changes laid over it: STUDY1_ROUND=2 python compare_... for round 2."""
    import os

    import yaml
    here, n = Path(__file__).resolve().parent, int(os.environ.get("STUDY1_ROUND", 1))
    base = yaml.safe_load((here / "plan.yaml").read_text())
    return base | (yaml.safe_load((here / f"round{n}" / "plan.yaml").read_text()) if n > 1 else {}) | {"round": n}


def differs(shown, raw, whole=False):
    """Where two arrays differ, by the plan's rule. Blank (NaN) against blank is the same; blank against a number is not decided here."""
    a, b = np.asarray(shown, float), np.asarray(raw, float)
    if whole:
        return a != b
    with np.errstate(invalid="ignore"):
        return np.abs(a - b) > REL * np.maximum(np.abs(a), np.abs(b))


def gen_files(folder, generation: int, agent: "str | None" = None) -> list:
    """The parquet files of one cell, in the order they were written. The cell of a generation is the one with the most files."""
    cells = {}
    for f in glob.glob(f"{folder}/**/history/**/generation={generation}/agent_id=*/*.pq", recursive=True):
        cells.setdefault(Path(f).parent.name.split("=")[1], []).append(f)
    if not cells:
        return []
    a = agent or max(cells, key=lambda k: len(cells[k]))
    return sorted(cells[a], key=lambda f: int(Path(f).stem))


class Raw:
    """The model's own output for one cell."""

    def __init__(self, files):
        import pyarrow.parquet as pq
        self._pq, self.files = pq, files
        self.schema = pq.ParquetFile(files[0]).schema_arrow
        self.times = self.scalar("global_time")

    def scalar(self, column) -> np.ndarray:
        return np.concatenate([np.array([np.nan if x is None else float(x) for x in self._pq.read_table(f, columns=[column]).column(0).to_pylist()])
                               for f in self.files])

    def lists(self, column, width=None, dtype=float) -> np.ndarray:
        """steps x positions. A step whose list has another length (the first, before a listener has run) is NaN, or 0 for a whole type."""
        rows, blank = [], np.nan if np.issubdtype(dtype, np.floating) else 0
        for f in self.files:
            col = self._pq.read_table(f, columns=[column]).column(0)
            for ch in col.chunks:
                off, val = ch.offsets.to_numpy(), ch.values.to_numpy(zero_copy_only=False)
                rows += [val[a:b] for a, b in zip(off[:-1], off[1:])]
        width = width or max(len(r) for r in rows)
        out = np.full((len(rows), width), blank, dtype)
        for k, r in enumerate(rows):
            if len(r) == width:
                out[k] = r
        return out

    def written(self, column) -> np.ndarray:
        """Which steps have a list at all."""
        import pyarrow.compute as pc
        return np.concatenate([pc.list_value_length(self._pq.read_table(f, columns=[column]).column(0)).to_numpy() for f in self.files]) > 0

    def scalars(self) -> list:
        return [n for n in self.schema.names if re.match(r"(u?int|float|double|bool)", str(self.schema.field(n).type))]


class V2ecoliRun:
    def __init__(self, folder, build):
        self.dir = Path(folder)
        self.meta = json.loads((self.dir / "meta.json").read_text())
        self.raw = Raw(gen_files(self.dir / "parquet", self.meta["generation"], self.meta["parquet_agent_id"]))
        self.build = build
        ids = self.raw._pq.read_table(self.raw.files[0], columns=["bulk__id"]).column(0)[0].as_py()
        self.species = {s: k for k, s in enumerate(ids)}
        self.counts = self.raw.lists("bulk__count", len(ids), np.int64)
        self.ledger = Ledger(self.dir, self.meta)


class Ledger:
    """The recorder's file: each process's change to each molecule in each step."""

    def __init__(self, folder, meta):
        with np.load(Path(folder) / "ledger.npz") as z:
            self.offsets, self.tick, self.writer, self.delta = z["offsets"], z["tick"], z["writer"], z["delta"]
            self.initial = z["initial"] if "initial" in z.files else None
        self.ids, self.writers = {s: k for k, s in enumerate(meta["bulk_ids"])}, [w["path"] for w in meta["writers"]]
        self.steps = meta["n_ticks"]

    def of(self, species):
        i = self.ids[species]
        s = slice(int(self.offsets[i]), int(self.offsets[i + 1]))
        return self.tick[s], self.writer[s], self.delta[s]

    def per_step(self, species, n) -> np.ndarray:
        t, _, d = self.of(species)
        out = np.zeros(n, d.dtype)
        np.add.at(out, t[t < n], d[t < n])
        return out

    def by_process(self, species, n) -> dict:
        t, w, d = self.of(species)
        t, w, d = t[t < n], w[t < n], d[t < n]
        return {self.writers[k]: {"made": d[(w == k) & (d > 0)].sum(), "used": -d[(w == k) & (d < 0)].sum(), "net": d[w == k].sum(),
                                  "active_ticks": len(set(t[w == k].tolist()))} for k in set(w.tolist())}


class Build:
    """v2ecoli's own build: what each position of its lists is, and its constants."""

    def __init__(self, cache):
        s = pickle.load(open(Path(cache) / "simData.cPickle", "rb"))
        tr, tl, me = s.process.transcription, s.process.translation, s.process.metabolism
        rna, cis, mono = tr.rna_data, tr.cistron_data, tl.monomer_data
        plain = lambda x: np.asarray(x.asNumber() if hasattr(x, "asNumber") else x)
        self.units = [str(x) for x in rna["id"]]
        self.mrna_units = [u for u, m in zip(self.units, rna["is_mRNA"]) if m]
        self.genes = [str(x) for x in cis["gene_id"]]
        self.mrna_genes = [g for g, m in zip(self.genes, cis["is_mRNA"]) if m]
        self.gene_start = dict(zip(self.genes, plain(cis["replication_coordinate"]).tolist()))
        self.gene_forward = dict(zip(self.genes, np.asarray(cis["is_forward"]).tolist()))
        self.gene_length = dict(zip(self.genes, plain(cis["length"]).tolist()))
        self.unit_start = dict(zip(self.units, plain(rna["replication_coordinate"]).tolist()))
        self.unit_length = dict(zip(self.units, plain(rna["length"]).tolist()))
        self.unit_half_life = dict(zip(self.units, (np.log(2) / plain(rna["deg_rate"]) / 60).tolist()))
        self.monomers = [str(x) for x in mono["id"]]
        self.monomer_gene = dict(zip(self.monomers, [str(x) for x in mono["cistron_id"]]))
        self.monomer_length = dict(zip(self.monomers, plain(mono["length"]).tolist()))
        # degradation rates are per second in the build
        self.monomer_half_life = dict(zip(self.monomers, (np.log(2) / plain(mono["deg_rate"]) / 60).tolist()))
        self.efficiency = dict(zip(self.monomers, plain(tl.translation_efficiencies_by_monomer).tolist()))
        self.reactions = sorted(me.reaction_stoich)
        self.factors = [str(x) for x in s.process.transcription_regulation.tf_ids]


def viva_mgen_alone(path, genes_csv) -> "tuple[np.ndarray, dict, dict]":
    """Times, amounts by molecule and scalars by column, from a run of viva-mgen by itself, named as the ids in its gene table."""
    with np.load(path) as z:
        times, columns, values = z["times"], [str(c) for c in z["columns"]], z["values"]
    ids = {}
    rows = list(csv.DictReader(open(genes_csv, encoding="utf-8")))
    for r in rows:
        ids.setdefault(r.get("symbol") or "", []).append(r["gene_id"])
    known = {r["gene_id"] for r in rows}
    name = lambda key: key if key in known or len(ids.get(key, [])) != 1 else ids[key][0]
    amounts, scalars = {}, {}
    for k, c in enumerate(columns):
        p = c.split("/", 2)             # a gene's name may hold a "/" itself
        if p[:2] == ["transcriptome", "rna_counts"]:
            amounts[name(p[2]) + "[c]"] = values[:, k]
        elif p[:2] == ["proteome", "protein_counts"]:
            amounts[name(p[2]) + "_MONOMER[c]"] = values[:, k]
        elif p[:2] == ["proteome", "complexes"]:
            amounts[p[2] + "[c]"] = values[:, k]
        else:
            if c in ("metabolism/atp", "metabolism/gtp"):
                amounts[p[1] + "[c]"] = values[:, k]
            scalars["listeners__" + "__".join(p)] = values[:, k]
    return times, amounts, scalars


def not_the_explorer() -> None:
    bad = [m for m in sys.modules if m.startswith("viva_wholecell_explorer")]
    if bad:
        sys.exit(f"the reference must not import the Explorer: {bad[:3]}")
