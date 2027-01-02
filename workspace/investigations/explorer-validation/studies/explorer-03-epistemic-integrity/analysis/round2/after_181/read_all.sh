#!/bin/bash
# the reading after #181, copy by copy.   read_all.sh control | a | b | c      Pages go to after181/pages. a, b and c use their own ports: two at a time
A=$(cd "$(dirname "$0")/.." && pwd); cd ~/.v2ecoli/study3r2; V=~/.v2ecoli/study7/values/.venv/bin/python; Y=~/.v2ecoli/study7/v2ecoli-clean/.venv/bin/python; W=$PWD; N=$W/after181
up() { # copy port family [options]
  ./startrates.sh $1 $3 $2 "${@:4}" > logs/a181_$1_$2.log 2>&1 & P=$!; for i in {1..180}; do curl -sf localhost:$2/api/runs >/dev/null && return; sleep 1; done; echo "$1 DID NOT START"; }
down() { kill $P; wait $P 2>/dev/null; }
look() { for l in "${@:2}"; do $V -B look.py $l $1 $N/jobs_$l.json $N/pages/$l.json; done; }
gap() { $V -B $A/gaps.py $1 $N/pages/gap_$2.json $N/jobs_gap_$2.json > logs/a181_gap_$2.log 2>&1 && echo "gap $2 read" || echo "gap $2 FAILED"; }
M=(--compare-with $W/model/viva-mgen $W/model/viva-mgen/datasets)
case $1 in
control) up clean 8521 v2ecoli; C=$P; up columns 8522 v2ecoli; look 8521 unreplayed control_clean & Q=$!; look 8522 columns control_columns; wait $Q; down; P=$C; down; $Y -B $A/control.py $N ;;
a) up clean 8521 v2ecoli; look 8521 unreplayed3 unreplayed180 alarms; down
   up clean 8521 v2ecoli "${M[@]}" --run $W/copies/clean/mgen_runs/mgen_s0; look 8521 side; down
   up clean 8521 mgen; look 8521 mgen_alarms; down ;;
b) up edited181 8522 v2ecoli; look 8522 edited181; mv $N/pages/edited181.json $N/pages/edited181_before.json; down; $Y -B $A/after_181/damage.py change || echo "change FAILED"; up edited181 8522 v2ecoli; look 8522 edited181; down
   for c in match match2; do up $c 8522 v2ecoli "${M[@]}"; look 8522 $c; down; done
   for c in mgen_rates mgen_nofile mgen_novalue; do up $c 8522 mgen; look 8522 $c; down; done ;;
c) for c in columns180 columns2 novalue novalue2 ids; do up $c 8523 v2ecoli; look 8523 $c; down; done
   up ids2 8523 v2ecoli; look 8523 ids2; gap 8523 ids2; down; up ids3 8523 v2ecoli; look 8523 ids3; gap 8523 ids3; down; up ids181 8523 v2ecoli; gap 8523 ids181; down ;;
esac; echo "$1 all read"
