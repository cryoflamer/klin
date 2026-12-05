import mpmath as m
import numpy as np
from code013 import roots, seed, mpF, K
m.mp.dps=65
f=lambda q:q+q*q/2
Phi=lambda q:q*q/2+q**3/6
L=lambda q,Q:2*Phi((q+Q)/2)-K*Phi(q)
g=lambda z:z[1]-K*f(z[0])/2

def run(n,h,j,guesses):
 kind,rt=roots[n];assert kind==2 and n%2
 def shot(t):
  z=seed(t,kind)
  for _ in range(n//2):z=mpF(*z)
  return g(z)
 rt=m.findroot(shot,(m.mpf(rt),m.mpf(rt)+m.mpf('1e-12')),tol=m.mpf('1e-55'))
 s=m.matrix(seed(rt,kind));z=s;M=m.eye(2);orbit=[]
 for _ in range(n):
  orbit.append(list(z));Q,P=mpF(*z);d=m.sqrt(1+2*P);a=K*(1+z[0]);M=m.matrix([[2*a/d-1,-2/d],[a,-1]])*M;z=m.matrix([Q,P])
 assert m.norm(z-s)<m.mpf('1e-45')
 tr=M[0,0]+M[1,1];mu=(tr+m.sqrt(tr*tr-4))/2;v=m.matrix([M[0,1],mu-M[0,0]]);v/=m.norm(v);v=v if v[0]>0 else -v
 oa=np.array([[float(x) for x in zz] for zz in orbit]);
 print('orbit',n,'mu',m.nstr(mu,18),'phase shift',(h*(-1-2*j))%n,flush=True)
 for extra in [0,2]:
  J=j+extra*n
  def trace(t,record=False):
   z=tuple(s+t*v);A=m.mpf(0);path=[z] if record else None
   for _ in range(J):
    Q,P=mpF(*z)
    if record:A+=L(z[0],Q);path.append((Q,P))
    z=(Q,P)
   return z,A,path
  ts=[];ends=[];acts=[]
  for guess in guesses:
   t=m.mpf(guess)/mu**extra
   t=m.findroot(lambda t:g(trace(t)[0]),(t*(1-m.mpf('1e-5')),t*(1+m.mpf('1e-5'))),tol=m.mpf('1e-52'))
   z,A,path=trace(t,True);assert abs(g(z))<m.mpf('1e-48');ts.append(t);ends.append(z);acts.append(A)
   arr=np.array([[float(x) for x in zz] for zz in path]);d=np.linalg.norm(arr[:,None,:]-oa[None,:,:],axis=2);near=d.argmin(axis=1);phase=((near-np.arange(J+1))*h)%n
   assert np.all(phase[:n]==0) and np.all(phase[-n:]==1)
   print('endpoint',extra,'t',m.nstr(t,22),'g',m.nstr(g(z),5),'near',int(near[-1]),'last phase',int(phase[-1]),'max nearest distance',format(d.min(axis=1).max(),'.12g'),flush=True)
  a,b=ts;qa,pa=s+a*v;qb,pb=s+b*v;Q1,Q2=ends[0][0],ends[1][0]
  I0=(pa+pb)*(qb-qa)/2
  dW=2*(acts[1]-acts[0])-K*(Phi(Q2)-Phi(Q1))+K*(Phi(qb)-Phi(qa))
  correction=2*I0-K*(Phi(qb)-Phi(qa))
  S=dW+correction
  print('area',n,extra,'raw action',m.nstr(dW,24),'seed correction',m.nstr(correction,24),'corrected',m.nstr(S,24),flush=True)
if __name__=='__main__':
 run(17,4,471,['-2.168185948264671e-8','-1.7508223048026694e-8'])
 run(305,72,6934,['-2.0389470539232856e-9','-1.6694691018111828e-9'])
