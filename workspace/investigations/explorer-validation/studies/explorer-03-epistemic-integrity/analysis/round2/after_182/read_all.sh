#!/bin/bash
# the reading after #182: the two damaged copies, and the two real runs side by side, each way round. Pages go to after182/pages
H=$(cd "$(dirname "$0")" && pwd); cd ~/.v2ecoli/study3r2; W=$PWD; N=$W/after182; mkdir -p $N/pages; V=~/.v2ecoli/study7/values/.venv/bin/python; Y=~/.v2ecoli/study7/v2ecoli-clean/.venv/bin/python
$Y -B - <<'P'
import json
w=lambda n,v: open(f"after182/jobs_{n}.json","w").write(json.dumps([dict(j,tries=160) for j in v])); J=lambda f: json.load(open(f"after181/jobs_{f}.json"))
w("match",J("match")); w("match2",J("match2")); w("side",J("side"))
q="run=mgen_s0&vsmodel=v2ecoli%40main&vsrun=basal_s0"; w("side_mgen",[dict(id=f"{k}{i}",page="browse",q=q,h="browse="+k) for i in range(6) for k in ("reactions","metabolites")])
P
up() { ./startunits.sh $1 $3 $2 "${@:4}" > logs/a182_$1_$2.log 2>&1 & P=$!; for i in {1..180}; do curl -sf localhost:$2/api/runs >/dev/null && return; sleep 1; done; echo "$1 DID NOT START"; }
look() { $V -B look.py $2 $1 $N/jobs_$2.json $N/pages/$2.json; }
M=(--compare-with $W/model/viva-mgen $W/model/viva-mgen/datasets); E=(--compare-with $W/model/v2ecoli $W/model/v2ecoli/out/cache)
( for c in match match2; do up $c 8521 v2ecoli "${M[@]}"; look 8521 $c; kill $P; wait $P 2>/dev/null; done
  up clean 8521 v2ecoli "${M[@]}" --run $W/copies/clean/mgen_runs/mgen_s0; look 8521 side; $Y -B $H/lists.py http://localhost:8521 basal_s0 viva-mgen@main mgen_s0 $N/lists_v2ecoli.json; kill $P ) &
( up numbers181 8522 mgen "${E[@]}" --run $W/copies/clean/runs/basal_s0; look 8522 side_mgen; $Y -B $H/lists.py http://localhost:8522 mgen_s0 v2ecoli@main basal_s0 $N/lists_mgen.json; kill $P ) & wait
echo read
