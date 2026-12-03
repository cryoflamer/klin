import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'92'))
from roots import *
seeds={33:[(2,-.8882559510457831),(2,-.8985601129957992)],109:[(2,-.8881901895748847),(2,-.8985948343757368)],360:[(1,1.5052035287043954),(2,-.8882003617514305)],1189:[(2,-.8881998035147521),(2,-.8985932049380754)],3927:[(2,-.8881998634236992),(2,-.8985931809088907)]}
for q,ss in seeds.items():
 n=5*q
 for k in np.arange(1.48815,1.488301,.000002):
  vals=[];new=[]
  for kind,x in ss:
   try:
    sol=root_scalar(lambda x:shot(x,k,n,kind),x0=x,fprime=True,method='newton',xtol=1e-14,maxiter=30);x=sol.root;z=np.array([x,0.]) if kind==2 else np.array([k*np.sin(x)/2,x-np.arcsin(k*np.sin(x)/2)]);w,M=it(z,k,n);R=(2-np.trace(M))/4;err=np.linalg.norm(w-z);assert err<1e-6 and np.isfinite(R);vals.append(R);new.append((kind,x))
   except Exception:break
  if len(new)!=2:print('fail',q,k,flush=True);break
  ss=new;print(q,'%.9f'%k,*vals,*[float(x) for _,x in ss],flush=True)
