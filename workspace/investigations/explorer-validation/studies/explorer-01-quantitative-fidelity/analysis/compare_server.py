"""Study 1: what the server answers, against the raw values (reference.py), for one v2ecoli recording.

    python compare_server.py <run> --server http://localhost:8451 --recording <folder with the raw files> --cache <build> --out results/x.json
"""
import argparse
import json
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import yaml

import reference as ref


class Checks:
    """Compared and wrong values, by limit and quantity."""

    def __init__(self):
        self.of = {}

    def add(self, limit, quantity, shown, raw, where, whole=False, against="the model's own output", size=None):
        """size: judge the difference against this amount, not against the value itself (round 2: net changes of amounts that are not whole)."""
        c = self.of.setdefault(f"{limit}/{quantity}", {"limit": limit, "quantity": quantity, "against": against, "compared": 0, "wrong": 0,
                                                       "blank": 0, "largest_relative_difference": 0.0, "examples": []})
        shown = np.atleast_1d(np.array([np.nan if x is None else x for x in shown] if isinstance(shown, (list, tuple)) else np.nan if shown is None else shown, float))
        raw = np.atleast_1d(np.asarray(np.nan if raw is None else raw, float))
        if shown.shape != raw.shape:
            c["compared"] += max(shown.size, raw.size)
            c["wrong"] += max(shown.size, raw.size)
            return self.example(c, where, f"{shown.size} values", f"{raw.size} values")
        blank = np.isnan(shown) & ~np.isnan(raw)
        extra = np.isnan(raw) & ~np.isnan(shown)                         # a number where the raw output has none
        both = ~np.isnan(shown) & ~np.isnan(raw)
        bad = np.zeros(shown.shape, bool)
        bad[both] = ref.differs(shown[both], raw[both], whole)
        if size is not None:
            strict = bad.copy()
            bad[both] = np.abs(shown[both] - raw[both]) > ref.REL * size
            c["right_only_by_size"] = c.get("right_only_by_size", 0) + int((strict & ~bad).sum())
            if (strict & ~bad).any():
                c["largest_right_only_by_size"] = max(c.get("largest_right_only_by_size", 0.0), float(np.abs(shown - raw)[strict & ~bad].max()))
        bad |= extra
        c["compared"] += int((both | extra).sum())
        c["blank"] += int(blank.sum())
        c["wrong"] += int(bad.sum())
        if (bad & both).any():
            a, b = shown[bad & both], raw[bad & both]
            c["largest_relative_difference"] = max(c["largest_relative_difference"], float((np.abs(a - b) / np.maximum(np.abs(a), np.abs(b))).max()))
        for k in np.flatnonzero(bad)[:3]:
            self.example(c, f"{where}, value {k}" if shown.size > 1 else where, shown[k], raw[k])
        for k in np.flatnonzero(blank)[:1]:
            c.setdefault("blank_examples", [])
            if len(c["blank_examples"]) < 5:
                c["blank_examples"].append({"where": f"{where}, value {k}", "raw": float(raw[k])})

    @staticmethod
    def example(c, where, shown, raw):
        if len(c["examples"]) < 40:
            c["examples"].append({"where": where, "shown": shown if isinstance(shown, str) else float(shown), "raw": raw if isinstance(raw, str) else float(raw)})


class Server:
    def __init__(self, base):
        self.base = base.rstrip("/") + "/api/"

    def __call__(self, path, **q):
        try:
            with urllib.request.urlopen(self.base + path + "?" + urllib.parse.urlencode(q), timeout=600) as r:
                return json.loads(r.read())
        except urllib.error.HTTPError as e:
            return {"error": e.read().decode()[:200], "status": e.code}

    def each(self, items, one, threads=4):
        with ThreadPoolExecutor(threads) as x:
            yield from zip(items, x.map(one, items))


WHOLE_CELL = {  # the page's quantity: the listener column that records it, by what the listener's own code says it is
    "dry_mass": "mass__dry_mass", "protein_mass": "mass__protein_mass", "small_molecule_mass": "mass__smallMolecule_mass",
    "rna_mass": "mass__rna_mass", "dna_mass": "mass__dna_mass", "cell_mass": "mass__cell_mass", "volume": "mass__volume",
    "n_oric": "replication_data__number_of_oric", "ppgpp": "growth_limits__ppgpp_conc",
    "elongation_rate": "ribosome_data__effective_elongation_rate",
    "replisomes": "unique_molecule_counts__active_replisome", "chromosomes": "unique_molecule_counts__full_chromosome",
    "active_ribosomes": "unique_molecule_counts__active_ribosome", "active_rnap": "unique_molecule_counts__active_RNAP",
    **{f"mass_{c}": f"mass__{c}_mass" for c in ("extracellular", "outer_membrane", "periplasm", "inner_membrane", "membrane", "cytosol",
                                                 "projection", "pilus", "flagellum")}}
WHOLE = {"n_oric", "replisomes", "chromosomes", "active_ribosomes", "active_rnap"}


def steps(C, quantity, shown, raw, where):
    """Recorded steps the reply does not hold, and points it holds that were not recorded: each is one wrong."""
    c = C.of.setdefault(f"every-step-drawn/{quantity}", {"limit": "every-step-drawn", "quantity": quantity, "against": "the model's own output", "compared": 0,
                                                         "wrong": 0, "blank": 0, "largest_relative_difference": 0.0, "examples": []})
    shown, raw = np.asarray(shown, float), np.asarray(raw, float)
    left, added = np.setdiff1d(raw, shown), np.setdiff1d(shown, raw)
    c["compared"] += len(raw)
    c["wrong"] += len(left) + len(added) + abs(len(shown) - len(np.unique(shown)))
    if len(left) or len(added):
        C.example(c, where, f"left out: {left[:3].tolist()}, added: {added[:3].tolist()}", f"{len(raw)} steps")


# the protein whose total the model's own list has wrong (corrections.md): the forms that hold one copy each, and the one that binds promoters
DNAA = ("PD03831[c]", ("PD03831[c]", "MONOMER0-160[c]", "MONOMER0-4565[c]"), "MONOMER0-160[c]")
MOVES_FACTORS = ("ecoli-tf-binding", "ecoli-tf-unbinding", "ecoli-chromosome-structure")


def molecules(run, ask, name, C):
    n = len(run.raw.times)
    lists = {k: run.raw.lists(f"listeners__rna_counts__{c}", len(run.build.mrna_units), np.int64)
             for k, c in (("count", "mRNA_counts"), ("full", "full_mRNA_counts"), ("partial", "partial_mRNA_counts"))}
    unit = {u: k for k, u in enumerate(run.build.mrna_units)}
    ids = sorted({s.rsplit("[", 1)[0] for s in run.species})
    seen = set()
    for i, r in ask.each(ids, lambda i: ask("run-molecule", run=name, id=i)):
        for v in r.get("species", []):
            s = v["species"]
            seen.add(s)
            if v.get("tu_mrna"):
                for k in lists:
                    C.add("counts-match-raw", f"transcripts of each unit: {k}", v[k], lists[k][:, unit[s]], s, True)
                continue
            raw = run.counts[:, run.species[s]]
            change = run.ledger.per_step(s, n)
            start = raw[0] - change[0]
            C.add("counts-match-raw", "molecules, every step", v["count"][1:], raw, s, True)
            C.add("counts-match-raw", "molecules, starting state", v["count"][0], start, s, True)
            C.add("counts-match-raw", "molecules, time of every step", v["time"], np.r_[0.0, run.raw.times], s)
            steps(C, "molecules", v["time"][1:], run.raw.times, s)
            C.add("changes-shown-as-recorded", "net change over the run", v["net"], raw[-1] - start, s, True)
            C.add("changes-shown-as-recorded", "recorded changes add up, step by step", change[1:], np.diff(raw), s, True)
            want = run.ledger.by_process(s, n)
            got = {w["path"]: w for w in v["writers"]}
            for p in want.keys() | got.keys():
                for k in ("made", "used", "net", "active_ticks"):
                    C.add("changes-shown-as-recorded", f"by process: {k}", got.get(p, {}).get(k, np.nan) if p in got else 0,
                          want[p][k] if p in want else np.nan, f"{s}, {p}", True, "the recorder's file")
            b = v["bins"]
            if b and b["series"]:
                total = np.sum([x["values"] for x in b["series"]], axis=0)
                last = np.searchsorted(run.raw.times, b["t1"], side="right")           # steps up to each window's end
                upto = np.r_[start, raw][last]
                C.add("changes-shown-as-recorded", "change in each time window", total, np.diff(np.r_[start, upto]), s, True)
    missing = sorted(set(run.species) - seen)
    C.of["counts-match-raw/molecules, every step"]["not_answered"] = len(missing)
    C.of["counts-match-raw/molecules, every step"]["not_answered_examples"] = missing[:20]
    for u in [c for c in run.raw.schema.names if c.startswith("listeners__unique_molecule_counts__")]:
        kind, raw = u.split("__")[-1], run.raw.scalar(u)
        for v in ask("run-molecule", run=name, id=f"unique:{kind}").get("species", []):
            shown = np.asarray(v["count"][1:], float)
            C.add("counts-match-raw", "molecules tracked one by one", shown, raw[:len(shown)], kind, True)
            steps(C, "molecules tracked one by one", v["time"][1:], run.raw.times, kind)


def whole_cell(run, ask, name, C):
    r = ask("cell", run=name)
    C.add("continuous-values-match-raw", "whole cell: time", r["time"], run.raw.times, "time")
    for k, v in r["series"].items():
        if k == "trna_charged":
            raw = np.nanmean(run.raw.lists("listeners__growth_limits__fraction_trna_charged"), axis=1)
        else:
            raw = run.raw.scalar("listeners__" + WHOLE_CELL[k])
        C.add("counts-match-raw" if k in WHOLE else "continuous-values-match-raw", "whole cell: every step", v, raw, k, k in WHOLE)


def every_number(run, ask, name, C):
    r = ask("recorded", run=name)
    C.add("continuous-values-match-raw", "recorded numbers: time", r["time"], run.raw.times, "time")
    shown = set()
    for col in (c for g in r["groups"] for c in g["columns"]):
        raw = run.raw.scalar(col["column"])
        shown.add(col["column"])
        C.add("continuous-values-match-raw", "recorded numbers: every step", col["values"], raw, col["column"])
        ok = raw[np.isfinite(raw)]
        for k, x in {"first": ok[0], "last": ok[-1], "min": ok.min(), "max": ok.max(), "mean": ok.mean()}.items():
            C.add("continuous-values-match-raw", "recorded numbers: first, last, lowest, highest, mean", col[k], x, f"{col['column']}, {k}")
    left = sorted(set(run.raw.scalars()) - shown - {"global_time"})
    C.of["continuous-values-match-raw/recorded numbers: every step"]["raw_columns_not_listed"] = left


def rates(run, ask, name, C):
    B = run.build
    flux = run.raw.lists("listeners__fba_results__reaction_fluxes", len(B.reactions), np.float64)
    flux = np.nan_to_num(flux)                                                          # the first step, before metabolism has run
    per_s = 1.0 / run.raw.scalar("listeners__enzyme_kinetics__counts_to_molar")
    at = {r: k for k, r in enumerate(B.reactions)}
    forward = sorted({r.removesuffix(" (reverse)") for r in B.reactions})
    none = 0
    for i, r in ask.each(forward, lambda i: ask("reaction", run=name, id=i)):
        s = r.get("series")
        if not s:
            none += 1
            continue
        f, b = at.get(i), at.get(i + " (reverse)")
        if f is None:
            f, b = b, None
        raw = (flux[:, f] - (flux[:, b] if b is not None else 0.0)) * per_s
        C.add("continuous-values-match-raw", "reaction rates: every step", s["rate"], raw, i)
        st = r.get("stats") or {}
        if "mean" in st:
            C.add("continuous-values-match-raw", "reaction rates: mean", st["mean"], raw.mean(), i)
    C.of["continuous-values-match-raw/reaction rates: every step"]["reactions_without_a_rate"] = none


def expression(run, ask, name, C):
    B, n = run.build, len(run.raw.times)
    m = run.raw.lists("listeners__rna_counts__mRNA_cistron_counts", len(B.mrna_genes), np.int64)
    got = ask("genome-values", run=name)["mrna"]
    for k, g in enumerate(B.mrna_genes):
        C.add("continuous-values-match-raw", "mean mRNA of each gene", got.get(g), m[:, k].mean(), g)
    mono = run.raw.lists("listeners__monomer_counts", len(B.monomers), np.int64)
    init = run.raw.lists("listeners__ribosome_data__ribosome_init_event_per_monomer", len(B.monomers), np.int64)
    ribo = run.raw.lists("listeners__ribosome_data__n_ribosomes_per_transcript", len(B.monomers), np.int64)
    wrote = run.raw.written("listeners__ribosome_data__n_ribosomes_per_transcript")
    pos = {x: k for k, x in enumerate(B.monomers)}
    protein, forms, binds = DNAA
    t, w, d = run.ledger.of(binds)
    moved = np.isin(w, [k for k, p in enumerate(run.ledger.writers) if p.split("/")[-1] in MOVES_FACTORS]) & (t < n)
    on = np.zeros(n, np.int64)
    np.add.at(on, t[moved], -d[moved].astype(np.int64))
    mono[:, pos[protein]] = sum(run.counts[:, run.species[s]] for s in forms) + np.cumsum(on)
    for i, r in ask.each([x.rsplit("[", 1)[0] for x in B.monomers], lambda i: ask("expression", run=name, id=i)):
        p = r.get("monomer") or {}
        k = pos.get(p.get("id"))
        if k is None:
            C.add("continuous-values-match-raw", "protein page answered", np.nan, 1.0, i)
            continue
        C.add("continuous-values-match-raw", "protein constants: half-life", p["half_life_min"], B.monomer_half_life[p["id"]], i)
        C.add("continuous-values-match-raw", "protein constants: length", p["length"], B.monomer_length[p["id"]], i)
        C.add("continuous-values-match-raw", "protein constants: translation efficiency", p["translation_efficiency"], B.efficiency[p["id"]], i)
        c = p.get("run")
        if c:
            C.add("counts-match-raw", "protein in all its forms: first and last", [c["first"], c["last"]], mono[[0, -1], k], i, True)
            C.add("continuous-values-match-raw", "protein in all its forms: mean", c["mean"], mono[:, k].mean(), i)
        t = p.get("translation")
        if t:
            C.add("counts-match-raw", "translation initiations, total", t["initiations_total"], init[:, k].sum(), i, True)
            C.add("continuous-values-match-raw", "ribosomes on its mRNA: mean", t["ribosomes_mean"], ribo[wrote, k].mean(), i)
        for u in r.get("tus") or []:
            C.add("continuous-values-match-raw", "unit constants: half-life", u["half_life_min"], B.unit_half_life[u["id"]], u["id"])
            C.add("continuous-values-match-raw", "unit constants: position from oriC", u["coordinate"], B.unit_start[u["id"]], u["id"])


def genome(run, ask, name, C):
    B, r = run.build, ask("genome")
    L = r["length"]
    known = set(B.genes)
    for g in r["genes"]:
        if g["id"] not in known:
            continue
        fwd = bool(B.gene_forward[g["id"]])
        C.add("continuous-values-match-raw", "genome: direction of each gene", float(g["forward"]), float(fwd), g["id"], True)
        C.add("continuous-values-match-raw", "genome: length of each gene", (g["to"] - g["from"]) % L + 1, B.gene_length[g["id"]], g["id"], True)
        C.add("continuous-values-match-raw", "genome: start of each gene from oriC", g["start"], B.gene_start[g["id"]], g["id"], True)
    C.add("continuous-values-match-raw", "genome: every gene of the model is there", len(known & {g["id"] for g in r["genes"]}), len(known), "genes", True)


def lineage(folder, ask, C, molecules, seed):
    """Every recorded number of a lineage, and molecules drawn at random, over all its generations."""
    import random
    import re
    line = next(x for x in ask("runs")["lineages"] if Path(x["path"]).resolve().is_relative_to(Path(folder).resolve()))["path"]
    gens = sorted({int(re.search(r"generation=(\d+)", str(p)).group(1)) for p in Path(folder).glob("*/history/*/*/*/generation=*")})
    cells = [c for c in (ref.gen_files(folder, g) for g in gens) if c]
    raws = [ref.Raw(c) for c in cells]
    starts = np.cumsum([0] + [int(r.times[-1] - r.times[0]) + 1 for r in raws])                  # each generation's own clock starts at 0
    times = np.concatenate([r.times + s for r, s in zip(raws, starts)])
    ids = raws[0]._pq.read_table(raws[0].files[0], columns=["bulk__id"]).column(0)[0].as_py()
    pick = sorted(random.Random(seed).sample([i for i in ids if "TU" not in i], molecules))
    at = [ids.index(i) for i in pick]
    counts = np.concatenate([r.lists("bulk__count", len(ids), np.int64)[:, at] for r in raws])   # one generation in memory at a time
    listed = [c["column"] for c in ask("lineage-columns", dir=line)["columns"]]
    ends = np.cumsum([len(r.times) for r in raws])
    todo = [(c, None) for c in listed] + [("bulk:" + i, k) for k, i in enumerate(pick)]
    for (c, k), r in ask.each(todo, lambda x: ask("lineage-series", dir=line, column=x[0]), threads=2):
        raw = counts[:, k] if k is not None else np.concatenate([x.scalar(c) for x in raws])
        limit, what = ("counts-match-raw", "lineage: molecules") if k is not None else ("continuous-values-match-raw", "lineage: recorded numbers")
        C.add(limit, what + ", every step", r.get("values"), raw, c, k is not None)
        steps(C, "lineage", r.get("time") or [], times, c)
        for g, a, b in zip(r.get("generations") or [], np.r_[0, ends[:-1]], ends):
            x = raw[a:b][np.isfinite(raw[a:b])]
            if len(x):
                C.add("continuous-values-match-raw", "lineage: first, last and mean of each generation", [g["first"], g["last"], g["mean"]], [x[0], x[-1], x.mean()], f"{c}, generation {g['gen']}")
    raw_scalars = set(raws[0].scalars())
    C.of["continuous-values-match-raw/lineage: recorded numbers, every step"]["raw_columns_not_listed"] = sorted(raw_scalars - set(listed) - {"global_time"})


PARTS = {"molecules": molecules, "whole_cell": whole_cell, "every_number": every_number, "rates": rates, "expression": expression, "genome": genome}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("run")
    ap.add_argument("--server", required=True)
    ap.add_argument("--recording", required=True, type=Path)
    ap.add_argument("--cache", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--parts", nargs="+", default=list(PARTS))
    a = ap.parse_args()
    C = Checks()
    if a.parts == ["lineage"]:
        plan = ref.plan()
        lineage(a.recording, Server(a.server), C, plan["server"]["lineage_molecules"], plan["seed"])
    else:
        run = ref.V2ecoliRun(a.recording, ref.Build(a.cache))
        for p in a.parts:
            PARTS[p](run, Server(a.server), a.run, C)
    ref.not_the_explorer()
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps({"run": a.run, "model": "v2ecoli", "parts": a.parts, "checks": list(C.of.values())}, indent=1) + "\n")
    for c in C.of.values():
        print(f"{c['wrong']:>9} wrong of {c['compared']:>10}, {c['blank']} blank | {c['quantity']}" + (f" | up to {c['largest_relative_difference']:.2g}" if c["wrong"] else ""))


if __name__ == "__main__":
    main()
