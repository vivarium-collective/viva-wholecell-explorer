"""Jobs for P6 and for the reader's control: five messages taken off damaged pages, five false values put where the data hold none."""
import json, glob, os, shutil
src = glob.glob('copies/clean/index/v2ecoli/views/parca_sources_code*')[0]; f = src.replace('clean', 'unsourced'); k = 'adjustments__protein_deg_rates_adjustments'
v = json.load(open(src)); v['files'].pop(k); json.dump(v, open(f, 'w'))
d = [x for x in json.load(open('copies/unsourced/damage.json')) if x[0] != 'P6'] + [["P6", k + " removed from the list of files the build reads"]]; json.dump(d, open('copies/unsourced/damage.json', 'w'), indent=1)
B = "run=basal_s0"; L = "listeners__"; G = "run=recorded:main_basal_seed2_10gen_reference:4"
W = lambda n, x: json.dump(x, open(f'jobs_{n}.json', 'w'))
rm = lambda s: "(()=>{let n=0;const w=document.createTreeWalker(document.body,NodeFilter.SHOW_TEXT);const a=[];while(w.nextNode())a.push(w.currentNode);for(const t of a){const e=t.parentElement;if(!e||e.closest('script,style')||!t.textContent.includes(" + json.dumps(s) + "))continue;(e.closest('.note,p,.psub,.cat')||e).remove();n++}return n})()"
add = lambda s: "(()=>{const p=document.createElement('p');p.textContent=" + json.dumps(s) + ";(document.querySelector('#content')||document.body).append(p);return 1})()"
J = lambda i, pg, q, h, do: dict(id=i, page=pg, q=q, h=h, do=[do])
W('unsourced2', [dict(id="P6", page="how", q=B, h="how")])
W('control_columns', [J("X1", "plots", B, f"plots={L}mass__volume", rm("Not recorded in this run")), J("X2", "id", B, "id=TU00062", rm("Transcription of this unit not recorded")), J("X6", "plots", B, f"plots={L}mass__volume", add("volume 1.417 fL")),
  J("X7", "measure", B, "measure", add("ppgpp conc 61.35 µM")), J("X8", "listener", B, "listener=unique_molecule_counts", add("active ribosome 15,213"))])
W('control_clean', [J("X3", "map", G, "map", rm("Replay required")), J("X4", "id", G, "id=EG10823-MONOMER", rm("Replay required")), J("X5", "compare", G + "&compare=basal_s0", "id=EG10823-MONOMER", rm("did not store changes by process")),
  J("X9", "map", G, "map", add("complexation → metabolism 4,271")), J("X10", "network", G, "network", add("ATPSYN-RXN -7.391"))])
