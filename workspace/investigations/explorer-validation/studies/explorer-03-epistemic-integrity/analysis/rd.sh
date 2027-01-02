#!/bin/zsh
# rd.sh <copy> <port> <family>: start that copy's Explorer, read its places, stop it
cd ~/.v2ecoli/study3; V=~/.v2ecoli/study7/values/.venv/bin/python
./start.sh $1 ${3:-v2ecoli} $2 ${@:4} > logs/$1.log 2>&1 & P=$!
for i in {1..60}; do curl -s localhost:$2/api/meta >/dev/null && break; sleep 1; done
$V look.py $1 $2 jobs_$1.json pages/$1.json; kill $P
