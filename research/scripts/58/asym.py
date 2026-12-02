from direct import *
from refine import orbit
for T in [.08,.15,.3]:
 K,M,P=10,9,9
 sym=Problem(T,K,M,P,nv=22,na=84);xs=np.load(f'fit_{T}_{K}.npy');p=Problem(T,K,M,P,nv=22,na=84,sym=False);q=Problem(T,K,M,P,83,193,sym=False,hold=True)
 for d in [0.,.02,-.1]:
  a=np.r_[xs,xs];a[K*M]+=d*T;a[p.n+K*M]-=d*T
  res=p.fit(a);print(T,d,res.status,res.nfev,'hold',q.stats(res.x),'geom',q.geometry(res.x),'diff',np.linalg.norm(res.x[:p.n]-res.x[p.n:]),flush=True)
  np.save(f'asym_{T}_{d}.npy',res.x)
