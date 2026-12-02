import numpy as np
from scipy.linalg import eigh_tridiagonal
b=.1403489895801544;k=.9149913135443741
def spec(D,N):
    levels=[]
    for j in range(3):
        n=np.arange(j,N,3,dtype=float);diag=b*((2*n+1)**2+1);off=-np.sqrt(2)*k*D*np.sqrt((n[:-1]+1)*(n[:-1]+2)*(n[:-1]+3));levels.append(eigh_tridiagonal(diag,off,select='i',select_range=(0,2),tol=1e-12)[0])
    return np.array(levels)
for D in [0,.25,.5,.75,1.,1.25,1.5,2.]:
    a=spec(D,240);bb=spec(D,480);print('D',D,'E0',bb[:,0],'split',np.ptp(bb[:,0]),'gap',np.min(bb[:,1])-np.max(bb[:,0]),'err',np.max(abs(a-bb)))
