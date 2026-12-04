import numpy as np
from scipy.linalg import solve_banded
from scipy.optimize import brentq
from finite import orbit,K,tw
import json
C=1.9877852260708222
AMPL=[1e-6,1e-5,1e-4,1e-3]
PAIRS=[(72,1292),(305,5473),(1292,23184)]
def solve(o,k,a):
 p,q,U=o;n=q//2-int(q%2==0);x=np.arange(1,n+1)*p%q/q;u=U[1:n+1].copy()
 def f(u):
  t=tw*(x+u);return np.r_[0,u[:-1]]-2*u+np.r_[u[1:],-u[-1] if q%2 else 0]-k/tw*np.sin(t)-a/(2*tw)*np.sin(2*t)
 for it in range(60):
  e=f(u);err=max(abs(e))
  if err<3e-15:break
  t=tw*(x+u);ab=np.ones((3,n));ab[1]=-2-k*np.cos(t)-a*np.cos(2*t);ab[1,-1]-=q%2;d=solve_banded((1,1),ab,-e)
  for j in range(25):
   w=u+2.**-j*d
   if max(abs(f(w)))<err:u=w;break
  else:raise ValueError('damping')
 else:raise ValueError('iterations')
 U=np.r_[0,u,[] if q%2 else [0],-u[::-1]];x=np.arange(q)*p%q/q+U;t=tw*x;h=np.empty(q);h[np.arange(q)*p%q]=x;gap=min(np.min(np.diff(h)),1+h[0]-h[-1])
 if gap<=0:raise ValueError('unordered hull')
 A,B,D,E=map(np.longdouble,(1,0,0,1))
 for v in (k*np.cos(t)+a*np.cos(2*t)).astype(np.longdouble):A,B,D,E=(1+v)*A+D,(1+v)*B+E,v*A+D,v*B+E
 err=max(abs(np.roll(U,1)-2*U+np.roll(U,-1)-k/tw*np.sin(t)-a/(2*tw)*np.sin(2*t)))
 if err>1e-14:raise ValueError('full residual')
 return (p,q,U),float((2-A-E)/4),float(gap),float(err),float(abs(A*E-B*D-1))
def main():
 old=None;p,q,pp,qq=1,4,0,1;seeds={};results=[]
 while q<=23184:
  old,_=orbit(p,q,old);seeds[q]=old;p,q,pp,qq=4*p+pp,4*q+qq,p,q
 for q,Q in PAIRS:
  def cross(k,a,oo):
   u=solve(oo[0],k,a);v=solve(oo[1],k,a);return v[1]-u[1],(u,v)
  def fit(k,a,oo,span):
   f=lambda z:cross(z,a,oo)[0]
   for _ in range(8):
    l,r=k-span,k+span
    if f(l)*f(r)<=0:break
    span*=2
   else:raise ValueError('no bracket')
   k=brentq(f,l,r,xtol=5e-15);e,v=cross(k,a,oo);return k,e,v
  k0,e,v=fit(K,0,[seeds[q],seeds[Q]],1e-7);base=[v[0][0],v[1][0]];print('BASE',q,Q,k0,e,v[0][1],v[1][1],flush=True)
  for sign in [-1,1]:
   prev_a=0.;prev_k=k0;oo=base
   for amp in AMPL:
    a=sign*amp
    try:
     for b in np.linspace(prev_a,a,int(np.ceil(abs(a-prev_a)/1e-4))+1)[1:]:
      guess=prev_k+C*(b-prev_a);k,e,v=fit(guess,b,oo,max(2e-9,abs(b-prev_a)*.02));oo=[v[0][0],v[1][0]];prev_a=b;prev_k=k
     pred=k0+C*a;f0=None;fp=None;fail=[]
     for label,kk in [('uncompensated',k0),('linear',pred)]:
      try:
       f,vs=cross(kk,a,oo)
       if label=='uncompensated':f0=f
       else:fp=f
      except ValueError as ex:fail.append(label+': '+str(ex))
     row=dict(q=q,Q=Q,a=a,k0=k0,k=k,pred=pred,error=k-pred,secant=(k-k0)/a,curvature=2*(k-pred)/a**2,cross=e,raw=f0,linear=fp,fail=fail,residues=[v[0][1],v[1][1]],min_gap=min(v[0][2],v[1][2]),max_res=max(v[0][3],v[1][3]),det_err=max(v[0][4],v[1][4]));results.append(row);print('ROW',json.dumps(row),flush=True)
    except ValueError as ex:print('FAIL',q,Q,a,str(ex),flush=True);break
 with open('results.json','w') as f:json.dump(results,f,indent=2)
if __name__=='__main__':main()
