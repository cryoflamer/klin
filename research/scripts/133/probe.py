import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'132'))
from roots import *
from scipy.optimize import brentq
k=1.477985821294993
cen,J,C=parent(k)
for p,q,kind,mid,span in [(1292,5473,2,-.8764691562,2e-6),(1292,5473,2,-.88836709,5e-6),(5473,23184,2,-.8764697343,2e-6),(5473,23184,1,1.4881431643,2e-5)]:
 n=5*q; x=np.linspace(mid-span,mid+span,81);f=np.array([shot(a,k,n,kind)[0] for a in x]);print('SCAN',q,kind,mid,np.isfinite(f).sum(),flush=True)
 for i in range(len(x)-1):
  if f[i]*f[i+1]<0:
   try:
    a=brentq(lambda a:shot(a,k,n,kind)[0],x[i],x[i+1],xtol=1e-15);z,_=initial(a,k,kind);w,M=it(z,k,n);W=winding(it(z,k,3 if kind==2 else 1)[0],k,q,cen,C);print('ROOT',q,kind,repr(a),'R',(2-np.trace(M))/4,'err',np.linalg.norm(w-z),'wind',W,flush=True)
   except Exception as e:print(e,flush=True)
