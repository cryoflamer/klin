import sys,glob
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'132'))
from roots import *
k=1.477985701709734045;cen,J,C=parent(k)
for fn in sorted(glob.glob('f*.log')):
 a=open(fn).read().split();q,kind=int(a[0]),int(a[1]);x=float(a[3]);z,_=initial(x,k,kind);w=winding(it(z,k,3 if kind==2 else 1)[0],k,q,cen,C);p={1292:305,5473:1292,23184:5473}[q];assert abs(w+p)<1e-6
 e=0.;hm=1.;fm=2.
 for j in range(5*q):
  P,y=z;t=np.arcsin(P)+y;Q=np.sqrt(1-P*P);V=np.array([-np.cos(t),-np.sin(t)]);N=np.array([-V[1],V[0]]);v0=np.array([-k,0.])+P*N-Q*V;h=1-v0@v0;B=v0@V;L=-B+np.sqrt(B*B+h);assert h>0 and 0<L<2*Q
  normal=v0+L*V;v=V-2*(V@normal)*normal;v[0]*=-1;normal[0]*=-1;u=normal@np.array([-v[1],v[0]]);zz,_=step(z,k);t1=np.arcsin(zz[0])+zz[1];v1=np.array([-np.cos(t1),-np.sin(t1)]);e=max(e,abs(u-zz[0]),np.max(abs(v-v1)));hm=min(hm,h);fm=min(fm,L,2*Q-L);z=zz
 print(q,kind,x,w,5*q,hm,fm,e,flush=True)
