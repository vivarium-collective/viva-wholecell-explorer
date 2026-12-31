"""The original code against the changed code, on many made-up inputs, for random faults that survivors.yaml says change
nothing: R046, R087 and R191 run the Explorer's own functions; R097 and R104 check the arithmetic the fault changes.

    python same_result.py <frozen copy of the Explorer>
"""
import sys, json, os, random, copy
from pathlib import Path
import numpy as np
FZ=Path(sys.argv[1]); sys.path.insert(0,str(FZ/'src'))
A=Path(__file__).resolve().parent
F={f['id']:f for f in json.load(open(A/'random_faults.json'))}
import types, warnings; warnings.simplefilter('ignore')
def both(i):
    f=F[i]; s=(FZ/f['file']).read_text(); assert s[f['start']:f['end']]==f['old']
    name='viva_wholecell_explorer.'+Path(f['file']).stem; out=[]
    for t in (s, s[:f['start']]+f['new']+s[f['end']:]):
        m=types.ModuleType(name+'_x'); m.__file__=str(FZ/f['file']); m.__package__='viva_wholecell_explorer'; sys.modules[m.__name__]=m
        exec(compile(t,f['file'],'exec'),m.__dict__); out.append(m)
    return out
def same(a,b):
    if isinstance(a,dict): return a.keys()==b.keys() and all(same(a[k],b[k]) for k in a)
    if isinstance(a,np.ndarray) or isinstance(a,(float,np.floating)):
        a,b=np.asarray(a),np.asarray(b)
        return a.shape==b.shape and (np.array_equal(a,b,equal_nan=True) if a.dtype.kind=='f' else np.array_equal(a,b))
    if isinstance(a,(list,tuple)): return len(a)==len(b) and all(map(same,a,b))
    if hasattr(a,'__dict__'): return same(vars(a),vars(b))
    return a==b
rng=np.random.default_rng(0)
a,b=both('R087'); n=0
for k in range(4000):
    sh=(int(rng.integers(0,4)),int(rng.integers(0,5))); v=rng.integers(0,2,sh).astype(float); v[rng.random(sh)<.3]=np.nan
    assert a.unchanging(v)==b.unchanging(v),v; n+=1
assert a.unchanging(np.zeros(0))==b.unchanging(np.zeros(0)); print('R087 same on',n)
a,b=both('R046'); T=0
from types import SimpleNamespace as N
for k in range(2000):
    S,M,K=4,int(rng.integers(1,9)),int(rng.integers(1,4)); q=rng.random((M,K)); q[rng.random((M,K))<.4]=np.nan; q[rng.random((M,K))<.1]=1.0
    y=rng.random((S,M)); d=rng.integers(0,2,(M,K)); g=['a','a','b','b']
    assert same(a.heat(y,N(q=q),d,g,'a'),b.heat(y,N(q=q),d,g,'a')); T+=1
print('R046 same on',T)
a,b=both('R191'); T=0; hits=0
for k in range(3000):
    g=['a']*2+['b']*2+['c']*int(rng.integers(1,3)); M=6; x=rng.poisson(rng.choice([0,.5,30],size=M),(len(g),M)).astype(float); x[rng.random(x.shape)<.35]=np.nan
    c={'b-a':{'b':1,'a':-1},'c-a':{'c':1,'a':-1},'c-ab':{'c':1,'a':-.5,'b':-.5}}
    kw=dict(min_mean=1.0)
    ra=a.compare(x,g,c,**kw); rb=b.compare(x,g,c,**kw); hits+=int(np.asarray(ra.on_off).sum())
    assert same(ra,rb),(x,g); T+=1
print('R191 same on',T,'with',hits,'on/off calls')
T=0
for k in range(5000):
    s=[None if random.random()<.1 else random.randrange(-5000,5000) for _ in range(8)]
    key=lambda m:(lambda i:(lambda v:(v<0,v))(0 if s[i] is None else (s[i]-77)*m))
    assert sorted(range(8),key=key(-1))==sorted(range(8),key=key(-2)); T+=1
print('R104 same order on',T)
for k in range(5000):
    v=[None if random.random()<.2 else random.randrange(-4,5) for _ in range(9)]
    assert -sum(x for x in v if x is not None and x<0)==-sum(x for x in v if x is not None and x<1)
print('R097 same sums on 5000')
