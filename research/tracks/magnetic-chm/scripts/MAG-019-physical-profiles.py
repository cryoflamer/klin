"""Exact physical residue profiles. Reproduce with arguments 16 zero or 16 other."""
import sympy as s
from sympy.polys.rings import ring
from sympy import QQ
from math import comb
import sys
from fractions import Fraction
R,u,v=ring('u,v',QQ); N=int(sys.argv[1]) if len(sys.argv)>1 else 15
mode=sys.argv[2] if len(sys.argv)>2 else 'zero'
def tr(p,n):return R.from_dict({ij:c for ij,c in R(p).items() if sum(ij)<=n})
def hom(p,n):return R.from_dict({ij:c for ij,c in R(p).items() if sum(ij)==n})
def mul(a,b,n):return tr(a*b,n)
def uni(cs,a,n):
 p=R.zero
 for c in reversed(cs):p=mul(p,a,n)+c
 return p
def root(a,n):return uni([QQ.convert(s.binomial(s.Rational(1,2),i)) for i in range(n+1)],a-1,n)
def inv(a,n):
 c=a.get((0,0));return uni([(-1)**i/c for i in range(n+1)],(a-c)/c,n)
def sw(a):return R.from_dict({(j,i):c for (i,j),c in a.items()})
def mono(a,n):return [a.get((i,0),0) for i in range(n+1)]
h2=QQ(3,4);L=root(1-QQ(2,3)*(u+v)-QQ(1,3)*(u-v)**2,N);B=root(1-QQ(2,3)*u-QQ(1,3)*u*u,N);A=(1-u)/2;X=(1+v-u)/2
w=tr(QQ(3,2)*(B*X-A*L),N);assert tr(w,1)==v
wp=[R.one]
for j in range(1,N+1):wp.append(mul(wp[-1],w,N))
from functools import lru_cache
@lru_cache(None)
def jseries(b,n):
 z=u
 for _ in range(n):z=tr(u-(uni(b,z,n)-z),n)
 J=tr(root(1-QQ(2,3)*z-QQ(1,3)*z*z,n)*uni([i*b[i] for i in range(1,n+2)],z,n),n)
 return tuple(mono(J,n))
def residual(q,n):
 q=tr(q,n+1);b=tuple(mono(q,n+1)); S=tr(q+sw(q),n)
 J=tr(q.diff(u)*sw(q.diff(u))-q.diff(v)*sw(q.diff(v)),n)
 return tr(L*J-uni(jseries(b,n),S,n),n)
def bs(n):return [tr(u**(n-2*j)*wp[2*j],N) for j in range(n//2+1) if n-2*j>=2]
def vec(p,n):return s.Matrix([p.get((n-i,i),0) for i in range(n+1)])
def combine(cs,bb):return sum((QQ.convert(c)*p for c,p in zip(cs,bb)),R.zero)
def mat(n):
 cols=[]
 for p in bs(n):
  d=hom(p,n).diff(u); cols.append(vec(d+sw(d)-n*p.get((n,0),0)*(u+v)**(n-1),n-1))
 return s.Matrix.hstack(*cols)
def solve(M,rhs):
 sol,params=M.gauss_jordan_solve(rhs);return sol.subs({t:0 for t in params})
def fit(q,n):return combine(solve(mat(n),-vec(hom(residual(q,n-1),n-1),n-1)),bs(n))
def ker(n):return [combine(c,bs(n)) for c in mat(n).nullspace()]
def hamilton(q,n):
 E=hom(residual(q,n-1),n-1); q=q+E.get((n-2,1),0)/(n*(n-1))*u**n
 E=hom(residual(q,n-1),n-1)
 assert not E.get((n-2,1),0)
 H=R.from_dict({(j+1,i+1):-4*c/((i+1)*(j+1)) for (i,j),c in E.items() if i%2 and j%2})
 assert H==sw(H) and all(i>=4 and j>=4 for i,j in H)
 return H
def check_direct(q,n,H):
 E=hom(residual(q,n-1),n-1);q=tr(q+E.get((n-2,1),0)/(n*(n-1))*u**n,n)
 def reverse(cs):
  z=u
  for _ in range(n):z=tr(u-(uni(cs,z,n)-z),n)
  return mono(z,n)
 def comp(p,a,b):
  aa=[R.one];bb=[R.one]
  for _ in range(n):aa.append(mul(aa[-1],a,n));bb.append(mul(bb[-1],b,n))
  return sum((c*mul(aa[i],bb[j],n) for (i,j),c in tr(p,n).items()),R.zero)
 def repeat4(p,q):
  x,y=u,v
  for _ in range(4):x,y=comp(p,x,y),comp(q,x,y)
  return x,y
 bet=tr(u-1+2*mul((A*A-h2*B*B)*X+2*h2*A*B*L,inv(1-u,n),n),n)
 phys=repeat4(v,sw(bet))
 ai=inv(B,n);aint=R.from_dict({(i+1,0):c/(i+1) for (i,j),c in ai.items() if j==0 and i<n})
 binv=reverse(mono(q,n));tc=mono(uni(mono(aint,n),uni(binv,u,n),n),n);f=reverse(tc)
 U=uni(tc,q,n);W=uni(tc,tr(q+sw(q),n),n)-U
 V=uni(tc,uni(f,u+v,n)-uni(f,u,n),n);target=repeat4(V,V-u-v)
 d1=tr(comp(U,*phys)-comp(target[0],U,W),n);d2=tr(comp(W,*phys)-comp(target[1],U,W),n)
 assert d1==H.diff(v) and d2==-H.diff(u),(n,d1-H.diff(v),d2+H.diff(u))
 print('DIRECT PASS',n+1,flush=True)
q=u
for n in range(2,7):q+=fit(q,n);assert not residual(q,n-1)
for n in range(7,N,2):
 D=n+1
 assert not residual(q,n-2)
 H=hamilton(q,n)
 I=list(range(4,D//2+1,2)); c=I[-1]; hi={i:H.get((i,D-i),0) for i in I}; bi={i:QQ((i-2)*(D-2-i)*comb(D,i),(c-2)*(D-2-c)*comb(D,c)) for i in I}
 norm=max(map(abs,hi.values())); rr={i:hi[i]/bi[i] for i in I}; delta=max((abs(rr[i]-rr[i+2]) for i in I[:-1]),default=0)
 print('PROFILE',mode,D,'H',hi,'ratio',float(D*delta/norm) if norm else 0,'local',float(D*abs(rr[c]-rr[c-2])/norm) if norm and len(I)>1 else 0,flush=True)
 if D==8:assert H==QQ(13,2916)*u**4*v**4
 if D>=12:check_direct(q,n,H)
 if n==N-1:break
 cand=[]
 for p in ker(n-2):
  pp=p+fit(q+p,n-1);assert not residual(q+pp,n-2);cand.append(pp)
 cand+=ker(n-1)+bs(n)
 E=hom(residual(q,n-1),n-1)
 cols=[vec(hom(residual(q+p,n-1),n-1)-E,n-1) for p in cand]
 M=s.Matrix.hstack(*cols);rhs=-vec(E,n-1)
 if D%4==2:
  target=QQ(1,1000) if mode=='other' and D==10 else QQ(0)
  M=M.col_join(s.Matrix([[p.get((n-1,0),0) for p in cand]]));rhs=rhs.col_join(s.Matrix([target-q.get((n-1,0),0)]))
 sol=solve(M,rhs);q=tr(q+combine(sol,cand),N);assert not residual(q,n-1),(D,residual(q,n-1))
 print('ACCEPT',D,'b',q.get((n-1,0),0),'rank',M.rank(),'cols',len(cand),flush=True)
 if n+1<N:q+=fit(q,n+1);assert not residual(q,n)
