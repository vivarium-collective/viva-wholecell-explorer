#!/bin/zsh
# Study 4: full copies of the three models, for the Explorer under test to use. Only reads the originals.
set -e
C=~/Documents/code; W=~/.v2ecoli/study4; M=$W/models
[[ -e $W ]] && { echo "$W exists already"; exit 1; }
mkdir -p $M $W/home $W/tmp $W/runs_mgen

tree() {                                   # tree <from> <to>: everything but out/, as clones, times kept
  mkdir -p $2
  for f in $1/*(DN); do [[ ${f:t} == (out|.explorer) ]] || cp -cRp $f $2/; done
}
repoint() {                                # repoint <original> <copy>: the environment's own links to its checkout
  for f in $2/.venv/lib/python3*/site-packages/{*.pth,*finder.py,*.dist-info/direct_url.json}(N); do
    grep -q "$1" $f && sed -i '' "s#$1#$2#g" $f || true
  done
  for f in $2/.venv/bin/*(N.); do           # and the scripts in it, which name their Python on the first line
    grep -qI "$1" $f && sed -i '' "s#$1#$2#g" $f || true
  done
}

# v2ecoli: its own .git, without the list of the other worktrees
tree $C/v2ecoli $M/v2ecoli
rm -rf $M/v2ecoli/.git/worktrees
mkdir -p $M/v2ecoli/out/browser/runs
for d in cache cache_with_aa cache_main_basal_clean main_baseline_21gen_s0; do cp -cRp $C/v2ecoli/out/$d $M/v2ecoli/out/; done
for r in basal_s0 with_aa_s0; do
  cp -cRp $C/v2ecoli/out/browser/runs/$r $M/v2ecoli/out/browser/runs/
  sed -i '' "s#$C/v2ecoli/#$M/v2ecoli/#g" $M/v2ecoli/out/browser/runs/$r/meta.json
done
repoint $C/v2ecoli $M/v2ecoli

# viva-mgen: no out/ folder, as in the original. Its run is kept apart, so that it does not hide a new out/ from git status
tree $C/viva-mgen $M/viva-mgen
cp -cRp ~/.v2ecoli/study7/v2ecoli-clean/out/browser/mgen_runs/mgen_s0 $W/runs_mgen/
sed -i '' "s#$C/viva-mgen/#$M/viva-mgen/#g" $W/runs_mgen/mgen_s0/meta.json
# a second run to compare it with: the same numbers under another name
cp -cRp $W/runs_mgen/mgen_s0 $W/runs_mgen/mgen_s0_again
repoint $C/viva-mgen $M/viva-mgen

# vEcoli: the checkout with a build is a linked worktree, so its history is cloned and its files laid over it
git clone -q --no-hardlinks $C/vEcoli $M/vEcoli
git -C $M/vEcoli checkout -q --detach $(git -C $C/vEcoli-upstream rev-parse HEAD)
# its remotes are those of the original, not the original itself
git -C $M/vEcoli remote remove origin
for r in $(git -C $C/vEcoli remote); do git -C $M/vEcoli remote add $r $(git -C $C/vEcoli remote get-url $r); done
for f in $C/vEcoli-upstream/*(DN); do
  [[ ${f:t} == (.git|out) ]] && continue
  rm -rf $M/vEcoli/${f:t}; cp -cRp $f $M/vEcoli/
done
mkdir -p $M/vEcoli/out
for d in kb cache upstream_tau_basal_s0_12gen; do cp -cRp $C/vEcoli-upstream/out/$d $M/vEcoli/out/; done
repoint $C/vEcoli-upstream $M/vEcoli

# compiled as in a checkout that has been used, so that a .pyc that appears later counts like any other file
for m in v2ecoli viva-mgen vEcoli; do (cd $M/$m && .venv/bin/python -m compileall -q -j 4 . > $W/compile_$m.log 2>&1 || true); done
echo copied
