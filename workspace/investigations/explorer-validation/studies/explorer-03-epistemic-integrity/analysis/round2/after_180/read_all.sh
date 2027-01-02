#!/bin/bash
# the reading after #180, copy by copy.   read_all.sh control | a | b      The unaltered copy's Explorer is up on 8521. Pages go to after180/pages
A=$(cd "$(dirname "$0")/.." && pwd); cd ~/.v2ecoli/study3r2; V=~/.v2ecoli/study7/values/.venv/bin/python; Y=~/.v2ecoli/study7/v2ecoli-clean/.venv/bin/python; W=$PWD; N=$W/after180;
up() { # copy port family [MODEL] [options]
  MODEL=$4 ./start180.sh $1 $3 $2 "${@:5}" > logs/after_$1_$2.log 2>&1 & P=$!; for i in {1..180}; do curl -sf localhost:$2/api/runs >/dev/null && return; sleep 1; done; echo "$1 DID NOT START"; }
down() { kill $P; wait $P 2>/dev/null; }
look() { for l in "${@:2}"; do $V -B look.py $l $1 $N/jobs_$l.json $N/pages/$l.json; done; }      # port label ...
gap() { $V -B $A/gaps.py $1 $N/pages/gap_$2.json $N/jobs_gap_$2.json > logs/after_gap_$2.log 2>&1 && echo "gap $2 read" || echo "gap $2 FAILED"; }
M=(--compare-with $W/model/viva-mgen $W/model/viva-mgen/datasets)
case $1 in
control) up columns 8522 v2ecoli; look 8521 unreplayed control_clean & Q=$!; look 8522 columns control_columns; wait $Q; down; $Y -B $A/control.py $N ;;
a) look 8521 unreplayed180 onerep alarms_gen alarms; gap 8521 clean; gap 8521 unreplayed180
  up clean 8523 mgen; look 8523 mgen_alarms; down ;;
b) up edited180 8524 v2ecoli; look 8524 edited180; mv $N/pages/edited180.json $N/pages/edited180_before.json; down; up deleted 8524 v2ecoli; look 8524 deleted; mv $N/pages/deleted.json $N/pages/deleted_before.json; down
  $Y -B $A/after_180/damage.py change || echo "change FAILED"
  up edited180 8524 v2ecoli; look 8524 edited180; down; up deleted 8524 v2ecoli; look 8524 deleted; down
  for c in columns180 text180 novalue novalue3 cut cut2; do up $c 8522 v2ecoli; look 8522 $c; down; done
  up novalue2 8522 v2ecoli; look 8522 novalue2; gap 8522 novalue2; down; up ids2 8522 v2ecoli; look 8522 ids2; gap 8522 ids2; down; up unsourced 8522 v2ecoli; look 8522 unsourced; down
  for c in ids ids3 unsourced2; do up $c 8522 v2ecoli; gap 8522 $c; down; done
  up mgen_novalue 8522 mgen; look 8522 mgen_novalue; down; up units 8522 v2ecoli $W/model_units/v2ecoli; look 8522 units; down; up units3 8522 v2ecoli $W/model_units3/v2ecoli; look 8522 units3; down
  for c in match match2; do up $c 8522 v2ecoli "" "${M[@]}"; look 8522 $c; down; done ;;
esac; echo "$1 all read"
