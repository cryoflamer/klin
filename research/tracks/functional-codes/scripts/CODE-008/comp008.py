import bridge007 as b
import numpy as np
from scipy.optimize import root
import json,sys

def setup(q,l,k,s,N):
 b.k=k
 sn,p,e=b.solve_orbit(s,l)
 R,_=b.resid(q,l,sn,p,e)
 mats=b.matrices(q,l)
 u=e[0][1]/np.linalg.norm(e[0][1]);v=e[1][1]/np.linalg.norm(e[1][1])
 for A in mats[:N]:u=A@u;u/=np.linalg.norm(u)
 for A in mats[N:][::-1]:v=np.linalg.solve(A,v);v/=np.linalg.norm(v)
 D=np.linalg.det(np.array([u,v]));return R,D,sn,p,e

def run(N):
 M=max(N,55);a=json.load(open(f'/tmp/bridge007-{M}.json'));q=np.array(a['segments'][0])[M-N:M+N+1];s=np.array(a['saddles'][0]);l=0.;k=1.5
 s,p,e=b.solve_orbit(s,l);q,_,_=b.solve_segment(q,l,s,p,e);_,target,*_=setup(q,l,k,s,N);print('target',N,target,flush=True)
 rows=[];rejects=[];segs=[];saddles=[]
 def accept(q,l,k,s):
  R,D,sn,p,e=setup(q,l,k,s,N);z=(q[:-1]+q[1:])/2; der=b.df(z,l);pc=b.f(z[N-1],l)
  # f' positive on entire interval joining each midpoint to zero: concavity on (-pi/2,pi/2), and wedge endpoint -1.
  # Include the entire inverse branch between zero and all sampled midpoint values.
  zz=np.r_[z,(sn+np.roll(sn,-1))/2];lo=min(0.,min(zz));hi=max(0.,max(zz));crit=[lo,hi]
  if l<.5:
   a=np.arcsin(l/(1-l))
   for m in range(int(np.floor(lo/(2*np.pi)))-1,int(np.ceil(hi/(2*np.pi)))+2):
    crit.extend(x for x in [a+2*np.pi*m,np.pi-a+2*np.pi*m] if lo<x<hi)
  margin=min(b.df(np.array(crit),l))
  if margin<1e-3:raise ValueError('inverse margin')
  if not 0<k<2:raise ValueError('k range')
  d0=abs(q[0]-sn[0])*np.linalg.norm(e[0][1]);d1=abs(q[-1]-sn[4])*np.linalg.norm(e[1][1]);
  if max(d0,d1)>1e-5 or min(d0,d1)<1e-14:raise ValueError('tail distance')
  if max(abs(R))>1e-10 or abs(D-target)>1e-7:raise ValueError('residual')
  row=dict(l=l,k=k,q=q[N],p=pc,det=D,mu=float(e[0][0]),mind=float(min(der)),branch_margin=float(margin),minmid=float(min(z)),maxmid=float(max(z)),tail0=float(d0),tail1=float(d1),err=float(max(abs(R))))
  rows.append(row);segs.append(q.tolist());saddles.append(sn.tolist());print(row,flush=True);return sn
 s=accept(q,l,k,s);step=.001;attempt=0
 while l<1 and attempt<250:
  attempt+=1;ln=min(1,l+step); x=np.r_[q,k]
  if len(rows)>1:
   ratio=(ln-l)/(l-rows[-2]['l']);x+=ratio*(x-np.r_[segs[-2],rows[-2]['k']])
  def eq(x):
   R,D,*_=setup(x[:-1],ln,x[-1],s,N);return np.r_[R,D-target]
  try:
   sol=root(eq,x,tol=1e-10);qn,kn=sol.x[:-1],float(sol.x[-1]);
   if np.max(abs(qn-q))>.1 or abs(kn-k)>.05:raise ValueError('branch step')
   sn=accept(qn,ln,kn,s)
  except (ValueError,np.linalg.LinAlgError) as ex:
   rejects.append(dict(l=ln,step=step,reason=str(ex)));step/=2
   if step<1e-6:break
   continue
  q,k,s,l=qn,kn,sn,ln;step=min(.01,step*1.3)
 print('STOP',N,rows[-1],rejects[-5:],flush=True)
 return dict(N=N,target=target,rows=rows,rejects=rejects,segments=segs,saddles=saddles)
if __name__=='__main__':
 N=int(sys.argv[1]);json.dump(run(N),open(f'/tmp/comp008-{N}.json','w'),indent=1)
