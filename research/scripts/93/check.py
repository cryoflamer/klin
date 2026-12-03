import json,glob,numpy as np
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'92'))
from scan import parent,it
D={(d['q'],d['k']):d for f in glob.glob('*.out') for l in open(f) if l.startswith('{') for d in [json.loads(l)]}
qs=[33,109,360,1189,3927];ps=[10,33,109,360,1189]
for K in ['1.488157','1.48815722','1.4881575','1.488158']:
 print('SCALE',K)
 for q,m in zip(qs,qs[1:]):
  a,b=D[q,K],D[m,K];g=float(b['gap'])/float(a['gap']);d=(float(b['dg'])/float(b['gap']))/(float(a['dg'])/float(a['gap']));print(q,m,1/g,d,-np.log(g)/np.log(d))
 for q,m in zip(qs,qs[2:]):
  a,b=D[q,K],D[m,K];g=float(b['gap'])/float(a['gap']);d=(float(b['dg'])/float(b['gap']))/(float(a['dg'])/float(a['gap']));print('two',q,m,(1/g)**.5,d**.5,-np.log(g)/np.log(d))
for q,m in zip(qs,qs[1:]):
 ks=np.array([1.488157,1.488158]);u=[np.log(max(map(float,D[m,K]['R']))/max(map(float,D[q,K]['R']))) for K in ['1.488157','1.488158']];print('cross',q,m,ks[0]-u[0]*(ks[1]-ks[0])/(u[1]-u[0]))
count=bad=0;hmin=dtmin=1.;err=max_closure=0.;badwind=[];minsep=1.
for (q,K),d in sorted(D.items()):
 k=float(K);n=5*q;cen,J,C=parent(k)
 for j,x in enumerate(map(float,d['roots'])):
  if n%2==0 and j==0:p=k*np.sin(x)/2;y=x-np.arcsin(p)
  else:p,y=x,0.
  z=np.array([p,y]);P=[];Y=[]
  for _ in range(n):
   P.append(p);Y.append(y);t=np.arcsin(p)+y;u=k*np.sin(t)-p;p,y=u,np.arcsin(u)-t
  max_closure=max(max_closure,np.linalg.norm(np.array([p,y])-z));P,Y=np.array(P),np.array(Y);pts=np.stack([P,Y],1);ix=np.argmin(np.linalg.norm(pts[:5]-cen,axis=1));v=(pts[ix::5]-cen)@C.T;ang=np.arctan2(v[:,1],v[:,0]);wind=np.sum(np.angle(np.exp(1j*(np.roll(ang,-1)-ang))))/(2*np.pi)
  if abs(wind+ps[qs.index(q)])>1e-6:badwind.append((q,K,j,wind))
  t=np.arcsin(P)+Y;V=np.stack([-np.cos(t),-np.sin(t)],1);N=np.stack([-V[:,1],V[:,0]],1);Q=np.sqrt(1-P*P);w=np.array([-k,0.])+P[:,None]*N-Q[:,None]*V;B=np.sum(w*V,axis=1);h=1-np.sum(w*w,axis=1);L=-B+np.sqrt(B*B+h);dt=2*Q-L;ok=(h>0)&(dt>0)&(L>0);count+=n;bad+=sum(~ok);hmin=min(hmin,min(h));dtmin=min(dtmin,min(dt));rc=w+L[:,None]*V;vp=V-2*np.sum(V*rc,axis=1)[:,None]*rc;vp[:,0]*=-1;rc[:,0]*=-1;npv=np.stack([-vp[:,1],vp[:,0]],1);p2=np.sum(npv*rc,axis=1);u=k*np.sin(t)-P;t2=2*np.arcsin(u)-t;tv=np.stack([-np.cos(t2),-np.sin(t2)],1);err=max(err,np.max(abs(p2-u)),np.max(abs(vp-tv)))
print('TOTAL',len(D),count,bad,hmin,dtmin,err,max_closure,'max mp closure',max(float(d['err']) for d in D.values()),'badwind',badwind)
