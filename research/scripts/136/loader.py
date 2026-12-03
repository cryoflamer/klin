import sys
from pathlib import Path
base=Path(__file__).resolve().parent.parent
for n in ('129','126','125','131','130'):sys.path.insert(0,str(base/n))
from physical import *
from resolution import resize

def read(n,R,paths):
 w=np.full((2,n+1,n+1,6),np.nan);ctrl=[]
 for path in paths:
  for l in Path(path).read_text().splitlines():
   a=l.split()
   if a[0]=='FAIL':raise ValueError(l)
   if a[0]!='ROW':continue
   i,j=map(int,a[2:4]);v=np.array(list(map(float,a[4:]))).reshape(2,10);w[:,i,j]=v[:,:6];w[:,n-j,n-i]=v[:,[0,2,1,5,4,3]]*np.array([1,-1,-1,1,1,1]);ctrl.extend(v[:,6:])
 assert np.isfinite(w).all();k=n//2;f=(w[0,:,k,0]-w[0,k,:,0])/2;fp=(w[0,:,k,1]-w[0,k,:,2])/2;fpp=(w[0,:,k,3]-w[0,k,:,5])/2
 w[:,:,:,0]-=f[:,None]-f[None,:];w[:,:,:,1]-=fp[:,None];w[:,:,:,2]+=fp[None,:];w[:,:,:,3]-=fpp[:,None];w[:,:,:,5]+=fpp[None,:]
 pair=[Poly(a[:,:,0],R,True) for a in w];x=nodes(n,R);err=np.max(abs(np.array([[[a.eval(i,j) for j in x] for i in x] for a in pair])-w),axis=(1,2));print('SAMPLE',len(ctrl),np.min(ctrl,axis=0),np.max(ctrl,axis=0),'JET_ERR',err,flush=True);return pair

if __name__=='__main__':
 n=int(sys.argv[1]);pair=read(n,.95,sys.argv[2:]);np.savez(f'lens{n}.npz',c=vec(pair),sign=1);obs(pair,1,n)
