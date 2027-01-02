#!/bin/zsh
# Study 4, test 6: pair.sh <folder for the results> <seconds> <model> [<model> ...]: each model without the recorder, then with it
# The models run from their own clones, so that the copies the session will use stay as they were hashed.
S=~/.v2ecoli/study4; A=${0:a:h}; X=~/Documents/code/viva-wholecell-explorer-units-differ/src; fail=0
[[ $(git -C $X rev-parse --short=7 HEAD^{tree}) == $(git -C $X rev-parse --short=7 8631d3e^{tree}) ]] || { echo "not the version under test"; exit 1; }
export PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1 PYTHONHASHSEED=0 TMPDIR=$S/pair_tmp; mkdir -p $TMPDIR $S/pair_models
for m in ${@:3}; do
  R=$S/pair_models/$m; [[ -e $R ]] || cp -cRp $S/models/$m $R
  case $m in v2ecoli) B=$R/out/cache;; viva-mgen) B=$R/datasets;; vEcoli) B=$R/out/kb;; esac
  rm -rf $1/$m; mkdir -p $1/$m
  for arm in off on; do
    P=$R; [[ $arm == on ]] && P=$R:$X
    (cd $1/$m && PYTHONPATH=$P nice $R/.venv/bin/python -W ignore $A/observe.py $m $arm $R $B $1/$m/$arm --seconds $2 > $1/$m/$arm.log 2>&1) || { echo "$m $arm FAILED"; tail -15 $1/$m/$arm.log; fail=1; }
    tail -1 $1/$m/$arm.log
  done
done
exit $fail
