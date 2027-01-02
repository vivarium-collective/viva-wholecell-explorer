#!/bin/zsh
# the second reading, copy by copy, two lanes. read_all.sh control | a | b
cd ~/.v2ecoli/study3r2; V=~/.v2ecoli/study7/values/.venv/bin/python; Y=~/.v2ecoli/study7/v2ecoli-clean/.venv/bin/python; W=$PWD; A=${0:A:h:h}
up() { # copy port family [MODEL] [options]
  MODEL=$4 ./start.sh $1 $3 $2 ${@:5} > logs/$1_$2.log 2>&1 & P=$!; for i in {1..180}; do curl -sf localhost:$2/api/runs >/dev/null && return; sleep 1; done; echo "$1 DID NOT START"; }
down() { kill $P; wait $P 2>/dev/null }
look() { for l in ${@:2}; do $V look.py $l $1 jobs_$l.json pages/$l.json; done }      # port label ...
gap() { $V $A/gaps.py $1 pages/gap_$2.json jobs_gap_$2.json > logs/gap_$2.log 2>&1 || echo "gap $2 FAILED" }
M=(--compare-with $W/model/viva-mgen $W/model/viva-mgen/datasets)
case $1 in
control) up columns 8522 v2ecoli; look 8522 columns control_columns; down & ( look 8521 unreplayed control_clean ) ; wait ;;
a) # the unaltered copy: its Explorer is up on 8521
  look 8521 unreplayed3 onerep clean clean3 alarms
  curl -sf "localhost:8521/api/comparison.csv?name=amino-acids-one-replicate" > pages/comparison.csv; curl -sf "localhost:8521/api/catalog?kind=proteins&run=basal_s0&comparison=amino-acids-one-replicate&format=csv" > pages/list.csv
  up checks 8523 v2ecoli; $Y -B $A/data_checks.py http://localhost:8523 http://localhost:8521 checks.json > logs/data_checks.log 2>&1 || echo "data checks FAILED"; look 8523 checks; down
  up clean 8523 mgen; look 8523 mgen_clean mgen_alarms; down ;;
b) for c in novalue3 novalue novalue2 ids3 ids ids2 unsourced unsourced2; do up $c 8522 v2ecoli; look 8522 $c; [[ -e jobs_gap_$c.json ]] && gap 8522 $c; down; done
  for c in columns2 cut cut2; do up $c 8522 v2ecoli; look 8522 $c; down; done
  up mgen_novalue 8522 mgen; look 8522 mgen_novalue; down
  up units 8522 v2ecoli $W/model_units/v2ecoli; look 8522 units; down; up units3 8522 v2ecoli $W/model_units3/v2ecoli; look 8522 units3; down; up units 8522 mgen $W/model_units/viva-mgen; look 8522 mgen_units; down
  for c in match match2; do up $c 8522 v2ecoli "" $M; look 8522 $c; down; done ;;
e) # edited and deleted runs: read, changed, read again, with the Explorer started anew in between
  both() { for c in edited edited2 edited3 deleted deleted2; do up $c 8524 v2ecoli; cp jobs_$c.json jobs_$c$1.json 2>/dev/null; look 8524 $c$1; down; done; cp jobs_mgen_edited.json jobs_mgen_edited$1.json 2>/dev/null; up mgen_edited 8524 mgen; look 8524 mgen_edited$1; down }
  both _before; $Y -B $A/edit.py old > logs/edit_old.log 2>&1 || echo "edit old FAILED"; $Y -B $A/edit.py new > logs/edit_new.log 2>&1 || echo "edit new FAILED"; $Y -B $A/second_reading/damage.py edit > logs/edit_3.log 2>&1 || echo "edit 3 FAILED"; both ;;
esac; echo "$1 all read"
