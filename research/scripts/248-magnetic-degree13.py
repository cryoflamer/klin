import sympy as s
from sympy.polys.rings import ring
from sympy import QQ
N=13
r,x,y=ring('x,y',QQ)
def tr(p,n=N):return r.from_dict({m:c for m,c in p.items() if sum(m)<=n})
def hom(p,n):return r.from_dict({m:c for m,c in p.items() if sum(m)==n})
def mul(a,b):return tr(a*b)
def pw(a,n):
 p=r.one
 for _ in range(n):p=mul(p,a)
 return p
def uni(cs,a):return sum((c*pw(a,i) for i,c in enumerate(cs)),r.zero)
def inv(a):
 a0=a.get((0,0),0);return uni([(-1)**i/a0 for i in range(N+1)],(a-a0)/a0)
def integ(a):return r.from_dict({(i+1,j):c/(i+1) for (i,j),c in a.items() if i+j<N})
t=s.symbols('t');co=s.Poly(s.series(s.sqrt(1+t-t*t/2),t,0,N+1).removeO(),t)
cs=[QQ.convert(co.nth(i)) for i in range(N+1)]
S=x-y+x*x+y*y/2;A=(1+S)/2;B=uni(cs,S);v=-S;w=tr(QQ(4,3)*(B*(QQ(1,2)+x)+A*(y-1)))
z=uni(cs,-x);C=(1+x+2*z)/3;U=(1+x-z)/3

def bcode(k6=0,k8=0,k10=0):
 I=integ(mul(QQ(7,2)*pw(U,4)+8*k6*pw(U,6)+16*k8*pw(U,8)+32*k10*pw(U,10),inv(C-U)))
 return integ(inv(2*C-1-mul(C-U,I)))
def solve(k6=0,k8=0,k10=0,choices=None,verbose=True):
 b=bcode(k6,k8,k10);qbase=uni([b.get((i,0),0) for i in range(N+1)],v)+QQ(7,64)*mul(pw(v,2),pw(w,4))+QQ.convert(k6)/16*mul(pw(v,2),pw(w,6))+QQ.convert(k8)/32*mul(pw(v,2),pw(w,8))+QQ.convert(k10)/64*mul(pw(v,2),pw(w,10))
 p=y;q=qbase;records=[]
 for n in range(2,N+1):
  P=[x**i*y**(n-i) for i in range(0,n+1,2)];Q=[mul(pw(w,i),pw(v,n-i)) for i in range(2,n-2,2)]
  polys=[a.diff(x)+a.diff(y) for a in P]+[-hom(a,n).diff(x) for a in Q]
  M=s.Matrix([[a.get((i,n-1-i),0) for a in polys] for i in range(n)])
  det=hom(p.diff(x)*q.diff(y)-p.diff(y)*q.diff(x),n-1)
  rhs=-s.Matrix([det.get((i,n-1-i),0) for i in range(n)])
  obs=[(a.T*rhs)[0] for a in M.T.nullspace()]
  if verbose:print(n,'rank',M.rank(),'unknowns',M.cols,'obs',obs,flush=True)
  if any(obs):return n,obs,records
  sol,pars=M.gauss_jordan_solve(rhs);vals=(choices or {}).get(n,[0]*len(pars));sol=[QQ.convert(c) for c in sol.subs(dict(zip(pars,vals)))]
  records.append((n,sol[:len(P)],sol[len(P):],len(pars)))
  p+=sum((a*c for a,c in zip(P,sol)),r.zero);q+=sum((a*c for a,c in zip(Q,sol[len(P):])),r.zero)
 assert tr(p.diff(x)*q.diff(y)-p.diff(y)*q.diff(x),N-1)==1
 return N+1,[],records

c=QQ(223,80);d=QQ(1439989,237440);t7=QQ(6091,11872)
def run(k10=0,t9=0,t11a=0,t11b=0,verbose=False):
 return solve(c,d,QQ.convert(k10),{7:[t7],9:[QQ.convert(t9)],11:[QQ.convert(t11a),QQ.convert(t11b)]},verbose)
if __name__=='__main__':
 n,obs,rec=run(verbose=True);print('BASE',n,obs,flush=True)
 base=s.Matrix(obs); cols=[]
 for a in range(4):
  vals=[0]*4;vals[a]=1
  n,obs,rec=run(*vals); print('unit',a,n,obs,flush=True);cols.append(s.Matrix(obs)-base)
 M=s.Matrix.hstack(*cols);print('M',M,'rank',M.rank(),'aug',M.row_join(-base).rank(),flush=True)
 assert M.rank()==M.row_join(-base).rank()==2
 sol,pars=M.gauss_jordan_solve(-base);sol=sol.subs({p:0 for p in pars});print('sol',sol,flush=True)
 n,obs,rec=run(*sol,verbose=True);print(n,obs)
 assert n==14 and not obs
 print('accepted coefficients',rec)
 print('b',bcode(c,d,QQ.convert(sol[0])))
