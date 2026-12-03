from audit import *
from itertools import combinations

n=int(sys.argv[1]);x=np.linspace(-.9,.9,19);data={}
for model in ('std','lens','wedge'):
 p,sg=align(f'{model}/constrained64_100.0.npz',n);s=Step(p,sg,n)
 data[model]=np.array([[[[f.eval(i,j) for j in x] for i in x] for f in pair] for pair in (p,s.out)])
 print('READY',model,flush=True)
for a,b in combinations(data,2):
 d=np.max(abs(data[a]-data[b]),axis=(2,3));ref=np.max(abs(data[a][...,0]),axis=(2,3));print('COMPARE',a,b,'relative action',d[:,:,0]/ref,'absolute jets',d,flush=True)
