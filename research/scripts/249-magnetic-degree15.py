import sympy as s
from sympy.polys.rings import ring
from sympy import QQ
N=15
r,x,y=ring('x,y',QQ)
def tr(p,n=N):return r.from_dict({m:c for m,c in p.items() if sum(m)<=n})
def hom(p,n):return r.from_dict({m:c for m,c in p.items() if sum(m)==n})
def mul(a,b):return tr(a*b)
def pw(a,n):
 p=r.one
 for _ in range(n):p=mul(p,a)
 return p
def uni(cs,a):
 p=r.zero
 for c in reversed(cs):p=mul(p,a)+c
 return p
def inv(a):
 a0=a.get((0,0),0);return uni([(-1)**i/a0 for i in range(N+1)],(a-a0)/a0)
def integ(a):return r.from_dict({(i+1,j):c/(i+1) for (i,j),c in a.items() if i+j<N})
t=s.symbols('t');co=s.Poly(s.series(s.sqrt(1+t-t*t/2),t,0,N+1).removeO(),t)
cs=[QQ.convert(co.nth(i)) for i in range(N+1)]
S=x-y+x*x+y*y/2;A=(1+S)/2;B=uni(cs,S);v=-S;w=tr(QQ(4,3)*(B*(QQ(1,2)+x)+A*(y-1)))
z=uni(cs,-x);C=(1+x+2*z)/3;U=(1+x-z)/3

def bcode(k6=0,k8=0,k10=0,k12=0):
 I=integ(mul(QQ(7,2)*pw(U,4)+8*k6*pw(U,6)+16*k8*pw(U,8)+32*k10*pw(U,10)+64*k12*pw(U,12),inv(C-U)))
 return integ(inv(2*C-1-mul(C-U,I)))
def solve(k6=0,k8=0,k10=0,k12=0,choices=None,verbose=True):
 b=bcode(k6,k8,k10,k12);qbase=uni([b.get((i,0),0) for i in range(N+1)],v)+QQ(7,64)*mul(pw(v,2),pw(w,4))+QQ.convert(k6)/16*mul(pw(v,2),pw(w,6))+QQ.convert(k8)/32*mul(pw(v,2),pw(w,8))+QQ.convert(k10)/64*mul(pw(v,2),pw(w,10))+QQ.convert(k12)/128*mul(pw(v,2),pw(w,12))
 p=y;q=qbase;records=[]
 for n in range(2,N+1):
  P=[x**i*y**(n-i) for i in range(0,n+1,2)];Q=[mul(pw(w,i),pw(v,n-i)) for i in range(2,n-2,2)]
  polys=[a.diff(x)+a.diff(y) for a in P]+[-hom(a,n).diff(x) for a in Q]
  M=s.Matrix([[a.get((i,n-1-i),0) for a in polys] for i in range(n)])
  pp=tr(p,n);qq=tr(q,n);det=hom(pp.diff(x)*qq.diff(y)-pp.diff(y)*qq.diff(x),n-1)
  rhs=-s.Matrix([det.get((i,n-1-i),0) for i in range(n)])
  obs=[(a.T*rhs)[0] for a in M.T.nullspace()]
  if verbose:print(n,'rank',M.rank(),'unknowns',M.cols,'obs',obs,flush=True)
  if any(obs):return n,obs,records
  sol,pars=M.gauss_jordan_solve(rhs);vals=(choices or {}).get(n,[0]*len(pars));sol=[QQ.convert(c) for c in sol.subs(dict(zip(pars,vals)))]
  records.append((n,sol[:len(P)],sol[len(P):],len(pars)))
  p+=sum((a*c for a,c in zip(P,sol)),r.zero);q+=sum((a*c for a,c in zip(Q,sol[len(P):])),r.zero)
 assert tr(p.diff(x)*q.diff(y)-p.diff(y)*q.diff(x),N-1)==1
 return N+1,[],records

c=QQ(223,80);d=QQ(1439989,237440);e=QQ(4177661533,370406400);t7=QQ(6091,11872);t9=QQ(9540095,7408128)
def run(k12=0,t11a=0,t11b=0,t13a=0,t13b=0,verbose=False):
 return solve(c,d,e,QQ.convert(k12),{7:[t7],9:[t9],11:[QQ.convert(t11a),QQ.convert(t11b)],13:[QQ.convert(t13a),QQ.convert(t13b)]},verbose)
if __name__=='__main__':
 import sys
 b=s.Matrix([s.Rational(1229180550686587,165942067200),-s.Rational(657771710654213,165942067200),s.Rational(291107677605231,608454246400),-s.Rational(1102211349577251,608454246400)])
 M=s.Matrix([[0,-s.Rational(7065,14),s.Rational(729,2)],[0,s.Rational(3879,14),-s.Rational(519,2)],[32,-s.Rational(1053,14),s.Rational(125,2)],[-s.Rational(192,7),s.Rational(2169,14),-s.Rational(153,2)]])
 assert M.rank()==M.row_join(-b).rank()==3
 sol=M.gauss_jordan_solve(-b)[0]
 print('solution',sol,flush=True)
 if '--verify-columns' in sys.argv:
  n,obs,_=run();assert n==15 and s.Matrix(obs)==b
  for i in range(3):
   v=[0]*3;v[i]=1;n,obs,_=run(*v);assert n==15 and s.Matrix(obs)-b==M[:,i]
 n,obs,rec=run(*sol,verbose=True);print('final',n,obs,flush=True);assert n==16 and not obs
 print('coeffs',rec,flush=True)
