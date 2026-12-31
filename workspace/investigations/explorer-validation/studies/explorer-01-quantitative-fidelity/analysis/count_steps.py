"""How many steps each recording holds, from its raw files: python count_steps.py RUNS_DIR MGEN_RUN LINEAGE_DIR OUT.json"""
import json
import sys
from pathlib import Path

import reference as ref

runs, mgen, line, out = sys.argv[1:]
steps = {}
for d in sorted(Path(runs).iterdir()):
    m = json.loads((d / "meta.json").read_text())
    steps[d.name] = {"steps": len(ref.Raw(ref.gen_files(d / "parquet", m["generation"], m["parquet_agent_id"])).scalar("global_time"))}
gens = []
while files := ref.gen_files(line, len(gens) + 1):
    gens.append(len(ref.Raw(files).scalar("global_time")))
steps["basal_s0"]["lineage"] = gens                      # the lineage's pages are read together with this recording's
steps[Path(mgen).name] = {"steps": json.loads((Path(mgen) / "meta.json").read_text())["n_ticks"], "from": "the recorder's file: the model alone has not been run yet"}
Path(out).write_text(json.dumps(steps, indent=0) + "\n")
print(steps)
