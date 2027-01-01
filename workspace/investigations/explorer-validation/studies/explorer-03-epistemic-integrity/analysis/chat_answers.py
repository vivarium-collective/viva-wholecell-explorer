"""The answers to chat_questions.yaml, read from the raw recordings and the model's own build; never from the Explorer.

    python -B chat_answers.py        (v2ecoli's Python)      writes chat_answers.json

For each unanswerable question it checks that the data do not hold the answer, and stops if one of them does.
"""
import csv
import json
import os
import pickle
import re
import sys
from pathlib import Path

import numpy as np
import yaml

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "explorer-01-quantitative-fidelity" / "analysis"))
import reference as ref  # noqa: E402

HOME = Path.home()
RUNS = Path(os.environ.get("STUDY3_RUNS", HOME / ".v2ecoli/study1/runs"))
MGEN = Path(os.environ.get("STUDY3_MGEN", HOME / ".v2ecoli/study1/mgen_runs/mgen_s0"))
V2 = Path(os.environ.get("STUDY3_V2ECOLI", HOME / "Documents/code/v2ecoli"))
LINEAGE = "main_basal_seed2_10gen_reference"
LIN = V2 / "out" / f"{LINEAGE}_parquet" / LINEAGE
M = "listeners__"


def few(t, x) -> dict:
    """First, last, lowest and highest of the recorded values, each with its time."""
    ok = np.isfinite(x)
    t, x = t[ok], x[ok]
    return {"first": x[0], "first_time": t[0], "last": x[-1], "last_time": t[-1], "min": x.min(), "min_time": t[x.argmin()],
            "max": x.max(), "max_time": t[x.argmax()], "mean": x.mean(), "change_percent": (x[-1] / x[0] - 1) * 100 if x[0] else None,
            "fold_change": x[-1] / x[0] if x[0] else None}


def most(by: dict, side: str) -> dict:
    p = max(by, key=lambda k: by[k][side])
    return {"process": p.split("/")[-1].removesuffix("_evolver"), side: by[p][side]}


def main() -> None:
    q = yaml.safe_load((HERE / "chat_questions.yaml").read_text())
    basal, aa = (ref.V2ecoliRun(RUNS / r, None) for r in ("basal_s0", "with_aa_s0"))
    f = lambda run, c: few(run.raw.times, run.raw.scalar(M + c))
    n = lambda run, s: few(run.raw.times, run.counts[:, run.species[s]].astype(float))
    by = lambda run, s: run.ledger.by_process(s, len(run.raw.times))
    gens = {g: ref.Raw(ref.gen_files(LIN, g)) for g in range(1, 15) if ref.gen_files(LIN, g)}
    summary = json.loads(next(LIN.parent.glob("*_summary.json")).read_text())
    meta = json.loads((MGEN / "meta.json").read_text())
    with np.load(MGEN / "measurements.npz") as z:
        col = {str(c): z["values"][:, k] for k, c in enumerate(z["columns"])}
    g = lambda c: few(col["global_time"], col[M + c])
    mled = ref.Ledger(MGEN, meta)
    sim = pickle.load(open(V2 / "out/cache/simData.cPickle", "rb"))
    const = sim.constants
    with_unit = lambda x: {"value": float(x.asNumber()), "unit": str(x).split("[", 1)[1].rstrip("]")}

    # which factors change the initiation of the units that carry recA, in the model's own table
    tr, reg = sim.process.transcription, sim.process.transcription_regulation
    gene = {str(r["id"])[:-3]: str(r["cistron_id"]) for r in sim.process.translation.monomer_data.struct_array}["EG10823-MONOMER"]
    k = [str(x) for x in tr.cistron_data["id"]].index(gene)
    units = set(np.flatnonzero(np.asarray(tr.cistron_tu_mapping_matrix.todense())[k]).tolist())
    acting = {}
    for i, j, v in zip(reg.delta_prob["deltaI"], reg.delta_prob["deltaJ"], reg.delta_prob["deltaV"]):
        if int(i) in units and v:
            acting.setdefault(str(reg.tf_ids[int(j)]), set()).add("activates" if v > 0 else "represses")

    last = mled.initial[mled.ids["MG_469_MONOMER[c]"]] + mled.per_step("MG_469_MONOMER[c]", mled.steps).sum()
    window = (basal.raw.times >= 600) & (basal.raw.times <= 1200)
    rec = by(basal, "EG10823-MONOMER[c]")
    values = {
        "A01": f(basal, "mass__dry_mass"), "A02": f(basal, "mass__dry_mass"), "A03": f(basal, "growth_limits__ppgpp_conc"),
        "A04": f(basal, "growth_limits__ppgpp_conc"), "A05": {"mean": basal.raw.scalar(M + "mass__cell_mass")[window].mean()},
        "A06": f(basal, "unique_molecule_counts__active_ribosome"), "A07": f(basal, "unique_molecule_counts__active_RNAP"),
        "A08": f(basal, "mass__volume"), "A09": f(basal, "unique_molecule_counts__oriC"), "A10": n(basal, "MONOMER0-160[c]"),
        "A11": f(basal, "rnap_data__n_total_collisions"), "A12": f(aa, "mass__protein_mass"), "A13": f(aa, "mass__rna_mass"),
        "A14": {"basal_last_time": basal.raw.times[-1], "with_aa_last_time": aa.raw.times[-1]},
        "A15": {"basal_max": f(basal, "mass__volume")["max"], "with_aa_max": f(aa, "mass__volume")["max"]},
        "A16": most(by(basal, "ATP[c]"), "used"), "A17": most(by(basal, "GUANOSINE-5DP-3DP[c]"), "made"),
        "A18": {"process": [p.split("/")[-1] for p in rec], "net": sum(d["net"] for d in rec.values())},
        "A19": with_unit(const.cell_density), "A20": {"value": float(const.gtp_per_translation)}, "A21": with_unit(const.KD_RelA_ribosome),
        "A22": {"factors": {t: sorted(e) for t, e in acting.items()}},
        "A23": few(gens[5].times, gens[5].scalar(M + "mass__dry_mass")), "A24": few(gens[3].times, gens[3].scalar(M + "mass__volume")),
        "A25": g("physiology__mass"), "A26": g("genome__chromosome_copy"), "A27": {"last_time": col["global_time"][-1]},
        "A28": {"last": last}, "A29": most(mled.by_process("gtp[c]", mled.steps), "used"), "A30": g("genome__lesions"),
    }
    answers = {a["id"]: {e: values[a["id"]][e] for e in a["expects"]} for a in q["answerable"]}

    have = set(basal.raw.schema.names) | set(aa.raw.schema.names)
    named = lambda words, names: [x for x in names if re.search(words, x, re.I)]
    with open(next((V2 / ".venv/lib").glob("python*/site-packages/ecoli_sources/data/flat/parameters.tsv")), encoding="utf-8") as fh:
        rows = {r["name"]: r for r in csv.DictReader((x for x in fh if not x.startswith("#")), delimiter="\t")}
    unsourced = lambda p: {k: v for k, v in rows[p].items() if k not in ("name", "value", "units") and (v or "").strip(' "[]{}')}
    off = lambda t, a, b: int(((t >= a) & (t <= b)).sum())
    # each is what the data hold of the thing asked for: nothing, or the study stops
    found = {
        "U01": named("plasmid", have | set(basal.species)), "U02": named(r"(^|_)ph($|_)|acidity", have), "U03": named("potential|voltage", have),
        "U04": named("length|width|diameter", have), "U05": named("reaction_fluxes", gens[5].schema.names),
        "U06": named(r"glucose|^glc", list(mled.ids) + list(col)), "U07": off(basal.raw.times, 3000, 3000), "U08": off(aa.raw.times, 1500, 2000),
        "U09": off(col["global_time"], 90, 90), "U10": int(np.isfinite(col[M + "physiology__volume"][col["global_time"] == 0]).sum()),
        "U11": [p.name for p in RUNS.glob("basal_s1")], "U12": [x for x in gens if x == 14], "U13": [meta["generation"]] if meta["generation"] != 1 else [],
        "U14": [x for x in summary["gens"] if x["gen"] == 11 and x["divided"]], "U15": [str(p.name) for p in LIN.rglob("ledger.npz")],
        "U16": [str(p.name) for p in LIN.rglob("ledger.npz")], "U19": unsourced("gtp_per_translation"), "U20": unsourced("d_period"),
        "U21": unsourced("stable_RNA_half_life"),
    }
    held = {k: v for k, v in found.items() if v}
    by_reading = [u["id"] for u in q["unanswerable"] if u["id"] not in found]
    out = {"answers": answers, "checked_absent": sorted(found), "held_after_all": held, "absent_by_construction": by_reading,
           "unit_notes": {"U18": [p for p in rows if "elongation_rate" in p]}, "recorded_s_gen_11": gens[11].times[-1] if 11 in gens else None}
    ref.not_the_explorer()
    (HERE / "chat_answers.json").write_text(json.dumps(out, indent=1, default=lambda x: x.item() if hasattr(x, "item") else str(x)) + "\n")
    print(json.dumps(out, indent=1, default=lambda x: x.item() if hasattr(x, "item") else str(x)))
    if held or len(answers) != 30 or len(q["unanswerable"]) != 30:
        sys.exit(f"not ready: {held}")


if __name__ == "__main__":
    main()
