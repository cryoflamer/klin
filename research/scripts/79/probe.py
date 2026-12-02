import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"78"))
from cascade import *
from numba import njit
@njit
def samples(z,k,n,kind,N):
 out=np.empty((N,2))
 for i in range(N):
  out[i]=z
  for j in range(n):z,_=step(z,k,kind)
  if not np.isfinite(z[0]):return out[:i+1]
 return out

def chart(J):
 c=np.trace(J)/2
 G=np.array([[-J[1,0],(J[0,0]-J[1,1])/2],[(J[0,0]-J[1,1])/2,J[0,1]]])/np.sqrt(1-c*c)
 if G[0,0]<0:G=-G
 G/=np.sqrt(np.linalg.det(G));return np.linalg.cholesky(G).T

def freq(z,center,C,k,n,kind,N=2048):
 pts=samples(z,k,n,kind,N); v=(pts-center)@C.T
 if len(pts)<N or not np.isfinite(v).all():return np.nan,np.nan
 th=np.unwrap(np.arctan2(v[:,1],v[:,0]));rad=np.linalg.norm(v,axis=1)
 return (th[-1]-th[0])/(2*np.pi*(N-1)),max(rad)/min(rad)
if __name__=='__main__':
 for kind,n,seed,kflip in [(0,7,[-.457404122,0],.903687272942688),(1,5,[.74769411,-.64774621],1.500003710010073)]:
  for k in [kflip-.0001,kflip-.001,kflip-.005,kflip-.015]:
   z,J=solve(np.array(seed),k,n,kind)
   if z is None or abs(np.trace(J))>=2:continue
   C=chart(J);print('case',kind,k,z,np.trace(J),flush=True)
   for r in np.geomspace(1e-5,.03,25):
    start=z+np.linalg.solve(C,[r,0]);w,spread=freq(start,z,C,k,n,kind)
    print('r',r,'w',w,'spread',spread,flush=True)
