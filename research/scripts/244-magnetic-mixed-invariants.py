import sympy as s
from sympy.polys.rings import ring
from sympy import QQ
r,x,y=ring('x,y',QQ);N=7

def tr(p,n=N): return r.from_dict({m:c for m,c in p.items() if sum(m)<=n})
def hom(p,n): return r.from_dict({m:c for m,c in p.items() if sum(m)==n})
def mul(a,b):return tr(a*b)
def powt(a,n):
 p=r.one
 for _ in range(n):p=mul(p,a)
 return p
S=x-y+x*x+y*y/2;a=(1+S)/2
t=s.symbols('t');co=s.Poly(s.series(s.sqrt(1+t-t*t/2),t,0,N+1).removeO(),t)
b=sum((QQ.convert(co.nth(i))*powt(S,i) for i in range(N+1)),r.zero)
v=-S;w=tr(QQ(4,3)*(b*(QQ(1,2)+x)+a*(y-1)))
assert hom(w,1)==x+y
basis={}
for n in range(2,N+1):
 P=[x**i*y**(n-i) for i in range(0,n+1,2)];Q=[mul(powt(w,i),powt(v,n-i)) for i in range(0,n+1,2)]
 polys=[p.diff(x)+p.diff(y) for p in P]+[-hom(q,n).diff(x) for q in Q]
 M=s.Matrix([[pol.get((i,n-1-i),0) for pol in polys] for i in range(n)])
 basis[n]=(P,Q,M)

def solve(choices=None):
 p=y;q=v;free=[];coeffs=[]
 for n,(P,Q,M) in basis.items():
  det=hom(p.diff(x)*q.diff(y)-p.diff(y)*q.diff(x),n-1)
  rhs=-s.Matrix([det.get((i,n-1-i),0) for i in range(n)])
  obs=[(z.T*rhs)[0] for z in M.T.nullspace()]
  if any(o!=0 for o in obs):return p,q,n,obs,free,coeffs
  sol,params=M.gauss_jordan_solve(rhs); vals=(choices or {}).get(n,[0]*len(params));free.append((n,len(params)))
  sol=[QQ.convert(c) for c in sol.subs(dict(zip(params,vals)))]
  coeffs.append((n,sol[:len(P)],sol[len(P):])); p=tr(p+sum((a*b for a,b in zip(sol,P)),r.zero));q=tr(q+sum((a*b for a,b in zip(sol[len(P):],Q)),r.zero))
 return p,q,N+1,[],free,coeffs
if __name__=='__main__':
 p,q,n,obs,free,coeffs=solve({6:[s.Rational(7,64),0]})
 print('result',n,obs,free);print('coeffs',coeffs);print('P',p);print('jacobian through degree 6',tr(p.diff(x)*q.diff(y)-p.diff(y)*q.diff(x),6))
 assert n==8 and tr(p.diff(x)*q.diff(y)-p.diff(y)*q.diff(x),6)==1
 for v6 in [s.Rational(-1,8),0,s.Rational(1,8),s.Rational(7,64)]:
  _,_,n,obs,_,_=solve({6:[v6,0]}); print('v6',v6,'n',n,'obs',obs)
