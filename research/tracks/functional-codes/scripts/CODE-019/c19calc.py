from c19 import *
import json
ss=lambda x:m.nstr(x,35)
def path(t,J):
 z=tuple(s+t*v);seq=[z]
 for _ in range(J):z=F(*z);seq.append(z)
 return seq
def root(J,r,guess,off=None):
 t=m.mpf(guess);off=abs(t)*m.mpf('1e-6') if off is None else m.mpf(off)
 t=m.findroot(lambda t:g(path(t,J)[-1],r),(t-off,t+off),tol=m.mpf('1e-52'));seq=path(t,J);assert abs(g(seq[-1],r))<m.mpf('1e-46');return t,seq
def action(seq):return m.fsum(2*Phi((a[0]+b[0])/2)-K*Phi(a[0]) for a,b in zip(seq,seq[1:]))
def chord(a,b):return (a[1]+b[1])*(b[0]-a[0])/2
def audit(seq,r):
 u=v.copy()
 for a,b in zip(seq,seq[1:]):u=DF(a,b)*u;u/=m.norm(u)
 q,p=seq[-1];DR=m.matrix([[1,0],[K*(1+q),-1]]) if r==1 else m.matrix([[-1,2/m.sqrt(1+2*p)],[0,1]])
 w=DR*u;D=(u[0]*w[1]-u[1]*w[0])/m.norm(w)
 full=seq+[R(z,r) for z in seq[-2::-1]];margin=float(min(phy(*np.array(full,dtype=float).T)));assert margin>0
 defect=max(m.norm(m.matrix(F(*z))-m.matrix(Z),m.inf) for z,Z in zip(full,full[1:]));assert defect<m.mpf('1e-45')
 return full,D,margin,defect
lim=[];areas=[]
for extra in [0,2]:
 fulls=[];ts=[]
 for J,guess in [(1324,'1.07255e-9'),(1288,'1.6383e-9')]:
  J+=extra*n;t,seq=root(J,2,m.mpf(guess)/mu**extra, m.mpf('1e-12')/mu**extra);full,D,margin,defect=audit(seq,2)
  assert (h*(1-2*J))%n==1
  while len(full)<2*(1324+extra*n)+1:full.append(F(*full[-1]))
  margin=min(margin,float(min(phy(*np.array(full,dtype=float).T))))
  assert margin>0
  fulls.append(full);ts.append(t);print('element',extra,J,ss(t),ss(D),margin,ss(defect), 'enddist',ss(m.norm(m.matrix(full[-1])-m.matrix(orb[1]))),flush=True)
 a,b=fulls;A=action(b)-action(a)+chord(a[0],b[0])-chord(a[-1],b[-1]);areas.append(A);print('A',extra,ss(A),flush=True)
 if extra==0:lim=ts
A=areas[0]
for J0,guesses in [(1639,['9.534e-10','1.69365e-9']),(1675,['1.0316e-9','1.66236e-9'])]:
 phase=(J0+17)%n;center=orb[phase];MM=m.eye(2)
 for i in range(n):MM=DF(orb[(phase+i)%n],orb[(phase+i+1)%n])*MM
 Q=lambda d: (d[0]*(MM*d)[1]-d[1]*(MM*d)[0])/(mu-1/mu)
 print('phase',phase,'center',list(map(ss,center)),flush=True)
 prev=None
 for j in range(5):
  J=J0+j*n;ts=[];seqs=[];ds=[];Ds=[];margins=[]
  for i in range(2):
   guess=m.mpf(guesses[i]) if prev is None else lim[i]+(prev[i]-lim[i])/mu**2
   off=m.mpf('1e-12') if prev is None else abs(guess-lim[i])/5
   t,seq=root(J,1,guess,off);full,D,margin,defect=audit(seq,1);ts.append(t);seqs.append(seq);ds.append(m.matrix(seq[-1])-m.matrix(center));Ds.append(D);margins.append(margin)
  a,b=seqs;S=2*(chord(a[0],b[0])+action(b)-action(a))-K*(Phi(b[-1][0])-Phi(a[-1][0]));E=2*A-S;pred=Q(ds[1])-Q(ds[0]);print('M',J0,j,J,'S',ss(S),'E',ss(E),'pred',ss(pred),'ratio',ss(pred/E),'Ahat',ss((S+pred)/2),'seed',list(map(ss,ts)),'d',list(map(lambda z:ss(m.norm(z)),ds)),'D',list(map(ss,Ds)),'margin',min(margins),flush=True);prev=ts
