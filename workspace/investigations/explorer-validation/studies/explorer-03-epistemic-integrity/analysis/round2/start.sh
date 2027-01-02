#!/bin/zsh
# a test Explorer on one copy: start.sh <copy> v2ecoli|mgen <port> [extra options]. MODEL: another copy of the model's code
W=~/.v2ecoli/study3r2; K=$W/copies/$1; export PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1 PYTHONPATH=$W/explorer/src MPLCONFIGDIR=$W/mpl
if [[ $2 == v2ecoli ]]; then M=${MODEL:-$W/model/v2ecoli}; C=$M/out/cache; D=runs; else M=${MODEL:-$W/model/viva-mgen}; C=$M/datasets; D=mgen_runs; fi
mkdir -p $K/$D $K/lineages $K/ws; cd $W
exec nice -n 10 ~/Documents/code/v2ecoli/.venv/bin/python -m viva_wholecell_explorer --model-repo $M --cache $C --port $3 --runs-dir $K/$D --index-dir $K/index/$2 --lineages-dir $K/lineages --workspace $K/ws "${@:4}"
