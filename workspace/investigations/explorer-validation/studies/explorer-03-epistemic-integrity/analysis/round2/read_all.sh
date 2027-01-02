#!/bin/zsh
# read the damaged copies: one(label, copy, port, v2ecoli|mgen, model's code, extra options). Two copies at a time.
cd ~/.v2ecoli/study3r2; V=~/.v2ecoli/study7/values/.venv/bin/python; W=$PWD
A=~/Documents/code/viva-wholecell-explorer-investigation/workspace/investigations/explorer-validation/studies/explorer-03-epistemic-integrity/analysis/round2
one() { # label copy port family jobs [MODEL] [options]
  MODEL=$6 ./start.sh $2 $4 $3 ${@:7} > logs/$1.log 2>&1 & local P=$!
  for i in {1..120}; do curl -sf localhost:$3/api/runs >/dev/null && break; sleep 1; done
  $V look.py $1 $3 jobs_$5.json pages/$1.json; kill $P; wait $P 2>/dev/null; }
v() { one $1 $1 $2 v2ecoli $1 "" ; }
Y=~/.v2ecoli/study7/v2ecoli-clean/.venv/bin/python
( v columns 8521; v columns2 8521; v novalue 8521; v novalue2 8521; v cut 8521; v cut2 8521; v unsourced 8521; v unsourced2 8521; one mgen_novalue mgen_novalue 8521 mgen mgen_novalue "" ) &
( v ids 8522; v ids2 8522; one units units 8522 v2ecoli units $W/model_units/v2ecoli; one mgen_units units 8522 mgen mgen_units $W/model_units/viva-mgen
  for m in match match2; do one $m $m 8522 v2ecoli $m "" --compare-with $W/model/viva-mgen $W/model/viva-mgen/datasets; done ) &
wait
( one edited_before edited 8521 v2ecoli edited ""; one mgen_edited_before mgen_edited 8521 mgen mgen_edited ""; one deleted2_before deleted2 8521 v2ecoli deleted2 "" ) &
( one deleted_before deleted 8522 v2ecoli deleted ""; one edited2_before edited2 8522 v2ecoli edited2 "" ) & wait
$Y -B $A/edit.py old > logs/edit_old.log 2>&1; $Y -B $A/edit.py new > logs/edit_new.log 2>&1; tail -n 3 logs/edit_old.log logs/edit_new.log
( v edited 8521; one mgen_edited mgen_edited 8521 mgen mgen_edited ""; v deleted2 8521 ) &
( v deleted 8522; v edited2 8522 ) & wait; echo all read
