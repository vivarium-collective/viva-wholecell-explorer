#!/bin/zsh
# a test Explorer on one copy: start.sh <copy> v2ecoli|mgen <port> [extra options]
W=~/.v2ecoli/study3; K=$W/copies/$1; X=${EXPLORER:-$W/explorer}; export PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1 PYTHONPATH=$X/src MPLCONFIGDIR=$W/mpl
cd ~/Documents/code/v2ecoli; G=~/Documents/code/viva-mgen
if [[ $2 == v2ecoli ]]; then M=$PWD; C=$PWD/out/cache; D=runs; else M=$G; C=$G/datasets; D=mgen_runs; fi
exec nice -n 10 .venv/bin/python -m viva_wholecell_explorer --model-repo $M --cache $C --port $3 --runs-dir $K/$D --index-dir $K/index/$2 --lineages-dir $K/lineages --workspace $K/ws "${@:4}"
