import sympy as s
from sympy.polys.rings import ring
from sympy import QQ
N=11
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
# x is dummy v here; sin(theta)/sqrt(2)=U, cos(theta)=C
z=uni(cs,-x);C=(1+x+2*z)/3;U=(1+x-z)/3
# K=7/8 sin^4, optional extra c6 sin^6, c8 sin^8

def bcode(k6=0,k8=0):
 I=integ(mul(QQ(7,2)*pw(U,4)+8*k6*pw(U,6)+16*k8*pw(U,8),inv(C-U)))
 return integ(inv(2*C-1-mul(C-U,I)))
def solve(k6=0,k8=0,choices=None,verbose=True):
 b=bcode(k6,k8);qbase=uni([b.get((i,0),0) for i in range(N+1)],v)+QQ(7,64)*mul(pw(v,2),pw(w,4))+QQ.convert(k6)/16*mul(pw(v,2),pw(w,6))+QQ.convert(k8)/32*mul(pw(v,2),pw(w,8))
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
if __name__=='__main__':
 print('SymPy',s.__version__)
 for c,t7 in [(0,0),(0,1),(1,0),(1,1)]:
  n,obs,_=solve(QQ(c),choices={7:[QQ(t7)]},verbose=False)
  assert n==9 and obs==[-s.Rational(223,20)+4*c,s.Rational(669,80)-3*c]
  print('degree 9',c,t7,obs)
 c=QQ(223,80)
 n,obs,_=solve(c,verbose=False);assert n==11
 base=s.Matrix(obs);cols=[]
 for d,opts in [(1,{}),(0,{7:[1]}),(0,{9:[1]})]:
  n,obs,_=solve(c,QQ(d),choices=opts,verbose=False);assert n==11
  cols.append(s.Matrix(obs)-base)
 M=s.Matrix.hstack(*cols)
 print('degree 11 base',base,'matrix',M)
 assert M.rank()==M.row_join(-base).rank()==2
 k8,t7,t9=M.gauss_jordan_solve(-base)[0].subs({'tau0':0})
 assert (k8,t7,t9)==(s.Rational(1439989,237440),s.Rational(6091,11872),0)
 n,obs,rec=solve(c,QQ.convert(k8),{7:[QQ.convert(t7)],9:[0]})
 assert n==12 and not obs
 print('accepted coefficients',rec)
 print('b',bcode(c,QQ.convert(k8)))
