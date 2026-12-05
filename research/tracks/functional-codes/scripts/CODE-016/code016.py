import sys
import numpy as np
import mpmath as m
from code013 import roots,seed,mpF,K,phy,k
m.mp.dps=65
f=lambda q:q+q*q/2
Phi=lambda q:q*q/2+q**3/6
L=lambda q,Q:2*Phi((q+Q)/2)-K*Phi(q)
def R(z,r):
 q,p=z
 return (q,K*f(q)-p) if r==1 else (2*(m.sqrt(1+2*p)-1)-q,p)
def g(z,r):
 q,p=z
 return p-K*f(q)/2 if r==1 else q-(m.sqrt(1+2*p)-1)
def setup(n):
 kind,rt=roots[n];assert kind==2
 def shot(t):
  z=seed(t,kind)
  for _ in range(n//2):z=mpF(*z)
  return g(z,1)
 rt=m.findroot(shot,(m.mpf(rt),m.mpf(rt)+m.mpf('1e-12')),tol=m.mpf('1e-55'))
 s=m.matrix(seed(rt,kind));z=tuple(s);M=m.eye(2);orb=[]
 for _ in range(n):
  orb.append(z);Q,P=mpF(*z);d=m.sqrt(1+2*P);a=K*(1+z[0]);M=m.matrix([[2*a/d-1,-2/d],[a,-1]])*M;z=(Q,P)
 assert m.norm(m.matrix(z)-s)<m.mpf('1e-45')
 tr=M[0,0]+M[1,1];mu=(tr+m.sqrt(tr*tr-4))/2;v=m.matrix([M[0,1],mu-M[0,0]]);v/=m.norm(v);v=v if v[0]>0 else -v
 return s,mu,v,orb

def path(s,v,t,J,r,record=True):
 z=tuple(s+t*v);seq=[z] if record else None
 for _ in range(J):
  z=mpF(*z)
  if record:seq.append(z)
 return seq if record else z

def root(s,v,J,r,t):
 t=m.mpf(t)
 return m.findroot(lambda t:g(path(s,v,t,J,r,False),r),(t*(1-m.mpf('1e-5')),t*(1+m.mpf('1e-5'))),tol=m.mpf('1e-52'))

def action(seq):return m.fsum(L(a[0],b[0]) for a,b in zip(seq,seq[1:]))
def chord(a,b):return (a[1]+b[1])*(b[0]-a[0])/2
ss=lambda x:m.nstr(x,25)
if __name__=='__main__':
 for n,h,J0,ja,jb,ta,tb in [(17,4,471,376,384,'-2.288e-8','-1.608e-8'),(305,72,6934,5526,5678,'-2.212e-9','-1.461e-9')]:
  if n!=int(sys.argv[1]):continue
  s,mu,v,orb=setup(n);print('orbit',n,'mu',ss(mu),flush=True)
  for extra in [0,2]:
   seqs=[];ts=[];Ds=[]
   for J,r,t in [(ja+extra*n,2,ta),(jb+extra*n,1,tb)]:
    t=root(s,v,J,r,m.mpf(t)/mu**extra);seq=path(s,v,t,J,r);assert abs(g(seq[-1],r))<m.mpf('1e-48');u=v.copy()
    for z,Z in zip(seq,seq[1:]):
     a=K*(1+z[0]);d=m.sqrt(1+2*Z[1]);u=m.matrix([[2*a/d-1,-2/d],[a,-1]])*u;u/=m.norm(u)
    q,p=seq[-1];w=(m.matrix([[1,0],[K*(1+q),-1]]) if r==1 else m.matrix([[-1,2/m.sqrt(1+2*p)],[0,1]]))*u;D=(u[0]*w[1]-u[1]*w[0])/m.norm(w)
    nu=(h*(-int(r==1)-2*J))%n;assert nu==1
    full=seq+[R(z,r) for z in seq[-2::-1]];T=2*(jb+extra*n)
    while len(full)<T+1:full.append(mpF(*full[-1]))
    defect=max(m.norm(m.matrix(mpF(*z))-m.matrix(Z),m.inf) for z,Z in zip(full,full[1:]));assert defect<m.mpf('1e-45')
    arr=np.array(full,dtype=float);margin=float(min(phy(*arr.T,k)));assert margin>0
    iend=(-int(r==1)-2*J+T)%n;dist=m.norm(m.matrix(full[-1])-m.matrix(orb[iend]));assert dist<m.mpf('1e-5')
    print('root',extra,r,J,'nu',nu,'seed',ss(t),'center',list(map(ss,seq[-1])),'D',ss(D),'margin',margin,'join',ss(defect),'endphase',iend,'enddist',ss(dist),flush=True)
    seqs.append(full);ts.append(t);Ds.append(D)
   a,b=seqs;I0=chord(a[0],b[0]);IT=chord(a[-1],b[-1]);dA=action(b)-action(a);S=dA+I0-IT
   print('elementary',extra,'dA',ss(dA),'I0',ss(I0),'IT',ss(IT),'area',ss(S),'twice',ss(2*S),'unscaled roots',list(map(ss,[x*mu**extra for x in ts])),flush=True)
