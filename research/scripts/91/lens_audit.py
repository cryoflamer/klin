import sys,glob,json,numpy as np
D={(d['n'],d['k']):d for f in glob.glob(sys.argv[1]+'/*.out') for l in open(f) if l.startswith('{') for d in [json.loads(l)]}
count=0;bad=0;hmin=np.inf;dtmin=np.inf;err=0.;rows=[]
for (n,K),d in sorted(D.items()):
 k=float(K);b=k/2
 for j,x in enumerate(map(float,d['roots'])):
  if n%2==0 and j==0:p=k*np.sin(x)/2;y=x-np.arcsin(p)
  else:p,y=x,0.
  P=[];Y=[]
  for _ in range(n):
   P.append(p);Y.append(y);t=np.arcsin(p)+y;u=k*np.sin(t)-p;p,y=u,np.arcsin(u)-t
  P,Y=np.array(P),np.array(Y);t=np.arcsin(P)+Y;theta=t+np.pi;V=np.stack([np.cos(theta),np.sin(theta)],1);N=np.stack([-V[:,1],V[:,0]],1);Q=np.sqrt(1-P*P);r=np.array([-b,0])+P[:,None]*N-Q[:,None]*V;w=r-np.array([b,0]);B=np.sum(w*V,axis=1);h=1-np.sum(w*w,axis=1);L=-B+np.sqrt(B*B+h);dt=2*Q-L;ok=(h>0)&(dt>0)&(L>0);count+=n;bad+=sum(~ok);hmin=min(hmin,min(h));dtmin=min(dtmin,min(dt));
  rc=r+L[:,None]*V;norm=rc-np.array([b,0]);vp=V-2*np.sum(V*norm,axis=1)[:,None]*norm;vp[:,0]*=-1;rc[:,0]*=-1;npv=np.stack([-vp[:,1],vp[:,0]],1);p2=np.sum(npv*(rc-np.array([-b,0])),axis=1);u=k*np.sin(t)-P;t2=2*np.arcsin(u)-t;tv=np.stack([-np.cos(t2),-np.sin(t2)],1);e=max(np.max(abs(p2-u)),np.max(abs(vp-tv)));err=max(err,e)
  if K in ['1.497461','1.4975']:rows.append((n,K,j,n,sum(~ok),min(h),min(dt),e))
print('TOTAL',len(D),count,bad,hmin,dtmin,err)
for r in rows:print(*r)
