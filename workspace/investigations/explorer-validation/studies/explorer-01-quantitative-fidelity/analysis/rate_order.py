import json,sys; from pathlib import Path; import numpy as np; import reference as ref
B=ref.Build(Path.home()/'Documents/code/v2ecoli/out/cache'); at={r:k for k,r in enumerate(B.reactions)}
pairs=[(k,at[r+' (reverse)']) for r,k in at.items() if r+' (reverse)' in at]; f,b=map(list,zip(*pairs))
for r in sys.argv[1:]:
    d=Path.home()/f'.v2ecoli/study1/round2/runs/{r}'; m=json.loads((d/'meta.json').read_text()); raw=ref.Raw(ref.gen_files(d/'parquet',m['generation'],m['parquet_agent_id']))
    x=np.nan_to_num(raw.lists('listeners__fba_results__reaction_fluxes',len(B.reactions))); c=raw.scalar('listeners__enzyme_kinetics__counts_to_molar')[:,None]
    first=(x[:,f]-x[:,b])/c; late=x[:,f]/c-x[:,b]/c; want=(x[:,f]-x[:,b])*(1/c)
    for n,y in (('scaled first, then subtracted',late),('subtracted first, then scaled',first)):
        w=ref.differs(y,want); print(r,n,int(w.sum()),'differ; largest difference',float(np.abs(y-want).max()),'largest rate among them',float(np.abs(want[w]).max()) if w.any() else 0)
