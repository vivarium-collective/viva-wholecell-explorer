"""The control: a copy of a run's raw output with 20 values altered, 10 counts by one molecule and 10 recorded numbers by 0.1%.

    python altered_copy.py <recording> <new folder>      writes altered.json beside the copy
"""
import json
import random
import shutil
import sys
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
import yaml

import reference as ref


def main(src: Path, dst: Path) -> None:
    rnd = random.Random(yaml.safe_load((Path(__file__).parent / "plan.yaml").read_text())["seed"])
    shutil.copytree(src, dst)
    meta = json.loads((dst / "meta.json").read_text())
    files = ref.gen_files(dst / "parquet", meta["generation"], meta["parquet_agent_id"])
    ids, done = pq.read_table(files[0], columns=["bulk__id"]).column(0)[0].as_py(), []
    for k in range(20):
        while True:
            f = rnd.choice(files)
            t = pq.read_table(f)
            row = rnd.randrange(t.num_rows)
            column = "bulk__count" if k < 10 else rnd.choice([n for n in t.schema.names if n.startswith("listeners__") and str(t.schema.field(n).type) == "double"])
            vals = t.column(column).to_pylist()
            if k < 10:
                j = rnd.randrange(len(ids))
                old = vals[row][j]
                if "TU" in ids[j]:                       # a unit's page shows its transcripts, another column
                    continue
                vals[row][j] = new = old + 1
            else:
                j, old = None, vals[row]
                if not old:                              # 0.1% of nothing is nothing
                    continue
                vals[row] = new = old * 1.001
            break
        t = t.set_column(t.schema.get_field_index(column), t.schema.field(column), pa.array(vals, t.schema.field(column).type))
        time = t.column("global_time")[row].as_py()
        pq.write_table(t, f)
        done.append({"column": column, "time": time, "molecule": ids[j] if j is not None else None, "was": old, "is": new})
    (dst / "altered.json").write_text(json.dumps(done, indent=1))


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
