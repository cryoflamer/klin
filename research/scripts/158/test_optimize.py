import numpy as np
from cycle import Step, unpack, vec, sym
from optimize import model, select, propose, trial
n,R,sg=6,1.05,1
c=np.zeros((2,n+1,n+1));c[:,1,1]=-R**2;c[:,2,0]=c[:,0,2]=.501*R**2/2
c[1,1,0]=.2*R;c[1,0,1]=-.2*R;c[:,4,0]=c[:,0,4]=.0001
p=unpack(c.ravel(),n,R);a=Step(p,3,1,n,R);b=Step(a.out,3,-1,n,R)
V=np.array([vec(p),vec(a.out),vec(b.out)])
rng=np.random.default_rng(157);x=np.zeros((3,2,n+1,n+1));x[:,:,:4,:4]=rng.normal(size=(3,2,4,4))*1e-6
V+=np.array([[sym(y) for y in row] for row in x]).reshape(V.shape)
z=model(V,sg,R);grids=select(z);print('COUNTS',[list(map(len,g)) for g in grids],flush=True)
try:
    corr=propose(V,z,grids,kmax=40)
except RuntimeError as ex:
    print('NO PROPOSAL',str(ex));raise
W,fac,base,new=trial(V,sg,R,grids,corr)
print('RESULT',fac,flush=True)
