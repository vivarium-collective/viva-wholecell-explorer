"""How many steps each recording holds, from its raw files: python count_steps.py RUNS_DIR MGEN_RUN LINEAGE_DIR OUT.json"""
import json
import sys
from pathlib import Path

import reference as ref

# charts drawn from a list the model has not written at its first step, by title: a step without a list has nothing to draw
FROM_LISTS = {t: "listeners__rnap_data__active_rnap_n_bound_ribosomes" for t in ("Ribosomes per RNA polymerase", "Fraction of RNA polymerases with a ribosome on their nascent mRNA", "Ribosomes on nascent mRNA")}

runs, mgen, line, out = sys.argv[1:]
steps = {}
for d in sorted(Path(runs).iterdir()):
    m = json.loads((d / "meta.json").read_text())
    raw = ref.Raw(ref.gen_files(d / "parquet", m["generation"], m["parquet_agent_id"]))
    steps[d.name] = {"steps": len(raw.scalar("global_time")), "no_list": {}}
    for title, column in FROM_LISTS.items():
        lengths = [0 if x is None else len(x) for f in raw.files for x in raw._pq.read_table(f, columns=[column]).column(0).to_pylist()]
        steps[d.name]["no_list"][title] = {"column": column, "first_steps": next((i for i, n in enumerate(lengths) if n), len(lengths)), "in_all": lengths.count(0)}
gens = []
while files := ref.gen_files(line, len(gens) + 1):
    gens.append(len(ref.Raw(files).scalar("global_time")))
steps["basal_s0"]["lineage"] = gens                      # the lineage's pages are read together with this recording's
steps[Path(mgen).name] = {"steps": json.loads((Path(mgen) / "meta.json").read_text())["n_ticks"], "from": "the recorder's file: the model alone has not been run yet"}
Path(out).write_text(json.dumps(steps, indent=0) + "\n")
print(steps)
