from cycle import *
from pathlib import Path
import hashlib
# Identical gauge, reflection and interpolation to 138/iterate.load.
n=40;R=1.05;q=109
w=np.full((2,n+1,n+1,6),np.nan);meta=None;controls=[]
for l in Path('bronze40-restored.log').read_text().splitlines():
 a=l.split()
 if a[0]=='META':meta=[int(a[2]),*map(float,a[4:])]
 if a[0]=='FAIL':raise ValueError(l)
 if a[0]!='ROW':continue
 _,i,j=map(int,a[1:4]);v=np.array(list(map(float,a[4:]))).reshape(2,8);w[:,i,j]=v[:,:6];w[:,n-j,n-i]=v[:,[0,2,1,5,4,3]]*np.array([1,-1,-1,1,1,1]);controls.extend(v[:,6:])
assert np.isfinite(w).all();k=n//2;g=w[0];f=(g[:,k,0]-g[k,:,0])/2;fp=(g[:,k,1]-g[k,:,2])/2;fpp=(g[:,k,3]-g[k,:,5])/2
w[:,:,:,0]-=f[:,None]-f[None,:];w[:,:,:,1]-=fp[:,None];w[:,:,:,2]+=fp[None,:];w[:,:,:,3]-=fpp[:,None];w[:,:,:,5]+=fpp[None,:];p=[Poly(v[:,:,0],R) for v in w];x=nodes(n,R);e=np.max(abs(np.array([[[a.eval(i,j) for j in x] for i in x] for a in p])-w),axis=(1,2));print('INTERP',e);print('MARGINS',np.min(controls,axis=0));np.savez('bronze40_initial.npz',c=vec(p),sign=(-1)**meta[0],R=R);a=np.load('bronze40_initial.npz',allow_pickle=False);assert np.array_equal(a['c'],vec(p));b=Path('bronze40_initial.npz').read_bytes();print('CHECKPOINT',len(b),hashlib.sha256(b).hexdigest(),a['c'].shape,a['sign'],a['R'])
