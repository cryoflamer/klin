import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'92'))
from roots import shot,interp,parent,it,root_scalar,np
k=float(sys.argv[1]); Z=interp(np.load('fine%.8f.npy'%k),np.arange(16384)/16384);out={1:[],2:[]}
for j in range(5):
 p,y=Z.T;t=np.arcsin(p)+y;g=p-k*np.sin(t)/2
 for kind,h,x in [(2,y,p),(1,g,t)]:
  for i in np.where(h*np.roll(h,-1)<0)[0]:
   a=h[i]/(h[i]-h[(i+1)%len(h)]);out[kind].append(x[i]+a*(x[(i+1)%len(h)]-x[i]))
 u=k*np.sin(t)-p;Z=np.stack([u,np.arcsin(u)-t],1)
print('seeds',out,flush=True)
for q in [10,33,109,360,1189,3927]:
 n=5*q
 for kind in ([2] if n%2 else [1,2]):
  for x in out[kind]:
   try:
    sol=root_scalar(lambda x:shot(x,k,n,kind),x0=x,fprime=True,method='newton',xtol=1e-14,maxiter=25);x=sol.root
    z=np.array([x,0.]) if kind==2 else np.array([k*np.sin(x)/2,x-np.arcsin(k*np.sin(x)/2)])
    w,M=it(z,k,n);print(q,kind,repr(x),'R',(2-np.trace(M))/4,'err',np.linalg.norm(w-z),flush=True)
   except Exception as e:print('fail',q,kind,e,flush=True)
