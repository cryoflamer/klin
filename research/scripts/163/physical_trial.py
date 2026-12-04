import sys
from pathlib import Path
import numpy as np
from cycle import Step, unpack, vec
from optimize import model, select, propose, trial, metrics

def save(path, **kw):
    with open(path,'xb') as f: np.savez_compressed(f,**kw)

def load(path):
    with np.load(path,allow_pickle=False) as a: return dict(a)

def grids_from(a):
    return [[a[f'grid{i}_{j}'] for j in range(3)] for i in range(6)]

stage=sys.argv[1]
if stage=='seed':
    a=load(sys.argv[2]); c=a['c']; R=float(a['R']); sign=int(a['sign']);n=int(np.sqrt(c.size/2))-1
    p=unpack(c,n,R);s=Step(p,3,sign,n,R);t=Step(s.out,3,-sign,n,R)
    V=np.array([vec(p),vec(s.out),vec(t.out)])
    z=model(V,sign,R);grids=select(z)
    base=metrics(z,grids)
    save('base.npz',V=V,sign=sign,R=R,base=base,**{f'grid{i}_{j}':np.asarray(g,dtype=float).reshape(-1,2) for i,group in enumerate(grids) for j,g in enumerate(group)})
    print('COUNTS',[[len(g) for g in group] for group in grids]);print('BASE',base)
elif stage=='proposal':
    a=load('base.npz');V=a['V'];R=float(a['R']);sign=int(a['sign']);grids=grids_from(a)
    z=model(V,sign,R);np.testing.assert_allclose(metrics(z,grids),a['base'],rtol=1e-10,atol=1e-12)
    kmax=int(sys.argv[2]);ridge=float(sys.argv[3]);weight=100.
    corr=propose(V,z,grids,weight,kmax,ridge)
    save('proposal.npz',**corr,kmax=kmax,ridge=ridge,weight=weight)
    print('CORRECTION',np.linalg.norm(corr['dv']),np.linalg.norm(corr['acc']))
elif stage=='trial':
    a=load('base.npz');corr=load('proposal.npz');V=a['V'];R=float(a['R']);sign=int(a['sign']);grids=grids_from(a)
    W,fac,base,new=trial(V,sign,R,grids,corr,float(corr['weight']))
    print('ACCEPTED',fac)
    if W is not None: save('accepted.npz',c=W,sign=sign,R=R,fac=fac,metrics=new)
else:raise ValueError(stage)
