"""Exact canonical target-code variation and two-block return-only minimax."""
import sympy as s
from sympy.polys.rings import ring
from sympy import QQ
from math import comb
import sys
R,x,y=ring('x,y',QQ)
def tr(p,n):return R.from_dict({ij:c for ij,c in R(p).items() if sum(ij)<=n})
def hom(p,n):return R.from_dict({ij:c for ij,c in p.items() if sum(ij)==n})
def mul(a,b,n):return tr(a*b,n)
def power(a,k,n):
 p=R.one
 for _ in range(k):p=mul(p,a,n)
 return p
def comp(p,a,b,n):
 if not p:return R.zero
 aa=[R.one];bb=[R.one]
 for _ in range(max(i for i,j in p)):aa.append(mul(aa[-1],a,n))
 for _ in range(max(j for i,j in p)):bb.append(mul(bb[-1],b,n))
 return sum((c*mul(aa[i],bb[j],n) for (i,j),c in p.items()),R.zero)
def uni(p,z,n):return comp(p,z,R.zero,n)
def inv(p,n):
 assert p.get((0,0))==1
 return sum(((-1)**j*power(p-1,j,n) for j in range(n+1)),R.zero)
def pb(a,b):return a.diff(x)*b.diff(y)-a.diff(y)*b.diff(x)
def Hvec(a,b,d):
 H=(y*hom(a,d-1)-x*hom(b,d-1))/d
 assert H.diff(y)==hom(a,d-1) and -H.diff(x)==hom(b,d-1),(d,H)
 return H
h=1+x/3-x*x/18+x**3/54-x**4/216
fp=inv(h,4);f=R.from_dict({(i+1,0):c/(i+1) for (i,j),c in fp.items()})
print('f',f)
N=5; Y=mul(y,h,N); S=x+Y
U=y
for _ in range(N):U=tr(U+uni(f,S,N)-f-uni(f,U,N),N)
V=U-S
F=(U,mul(uni(fp,U,N),V,N))
assert tr(F[0],2)==y and tr(F[1],2)==-x
T=(x,y)
for _ in range(4):T=tuple(comp(p,*T,N) for p in F)
A=[T[0]-x,T[1]-y]; L=[tr(a-(comp(a,*T,N)-a)/2,N) for a in A]
H4=Hvec(*L,4);H5=Hvec(*L,5);H6=Hvec(*L,6)
print('target H4,5,6',H4,H5,H6);assert H4==-x*x*y*y/9 and not H5 and H6==-(x**4*y*y+x*x*y**4)/108

def run(n):
 N=n+3;d=n+4;C=d//2
 df=x**n-QQ(2*n,3*(n+1))*x**(n+1)
 assert not any(c for (i,j),c in tr(h*h*df.diff(x),n+2).items() if i%2==0)
 dY=-mul(y,mul(df.diff(x),tr(h*h,3),N),N)
 dU=mul(uni(h,U,N),uni(df,S,N)-df-uni(df,U,N)+mul(uni(fp,S,N),dY,N),N)
 dV=dU-dY
 dF=(dU,mul(uni(df.diff(x),U,N),V,N)+mul(mul(uni(fp.diff(x),U,N),dU,N),V,N)+mul(uni(fp,U,N),dV,N))
 T0=(x,y);dT=(R.zero,R.zero)
 for _ in range(4):
  dT=tuple(comp(p,*T0,N)+sum(mul(comp(z.diff(v),*T0,N),w,N) for v,w in zip((x,y),dT)) for p,z in zip(dF,F))
  T0=tuple(comp(p,*T0,5) for p in F)
 assert all(not tr(p,n) for p in dT)
 if n==8:
  def ret(code):
   fp0=code.diff(x);Y0=mul(y,inv(fp0,N),N);S0=x+Y0;U0=y
   for _ in range(N):U0=tr(U0+uni(code,S0,N)-code-uni(code,U0,N),N)
   F0=(U0,mul(uni(fp0,U0,N),U0-S0,N));T=(x,y)
   for _ in range(4):T=tuple(comp(p,*T,N) for p in F0)
   return T
  q0=ret(f);q1=ret(f+df)
  assert tuple(a-b for a,b in zip(q1,q0))==dT
  print('independent finite code variation PASS n=8',flush=True)
 dL=tuple(tr(p-(comp(p,*T0,N)-p+sum(mul(comp(z.diff(v),*T0,N),w,N) for v,w in zip((x,y),dT))-p)/2,N) for p,z in zip(dT,T0))
 B=Hvec(*dL,n+2);B3=Hvec(*dL,n+3);B4=Hvec(*dL,n+4)
 expected=sum(QQ(-4,3)*QQ((i-2)*(n-i)*comb(n+2,i),(n+2)*(n+1))*x**i*y**(n+2-i) for i in range(4,n-1,2))
 assert B==expected,(n,B-expected)
 def inverse(H,D):
  c=D//2;I=list(range(4,(D-1)//2+1,2));center=H.get((c,c),0) if c%2==0 else 0
  def beta(i):return QQ((i-2)*(D-i-2)*comb(D,i),(c-2)**2*comb(D,c))
  return sum((H.get((i,D-i),0)-center*beta(i))/(QQ(-2,9)*(D-2*i))*(x**(i-1)*y**(D-i-1)-x**(D-i-1)*y**(i-1)) for i in I)
 W=inverse(B,n+2);assert pb(H4,W)==B
 Z=pb(H6,W)-B4
 Ze=R.from_dict({(i,j):v for (i,j),v in Z.items() if i%2==j%2==0})
 sw=lambda p:R.from_dict({(j,i):v for (i,j),v in p.items()})
 assert all(min(ij)>=4 for ij in Ze)
 assert all(min(ij)>=3 for ij in B3)
 assert all(min(ij)>=3 for ij in B4)
 W3=sum(v/(QQ(-2,9)*(j-i))*x**(i-1)*y**(j-1) for (i,j),v in B3.items())
 assert pb(H4,W3)==B3
 Ze=(Ze+sw(Ze))/2
 G=x**(n//2-1)*y**(n//2+1)-x**(n//2+1)*y**(n//2-1)
 a=inverse(pb(H6,G),d);v=inverse(Ze,d)
 aa=[a.get((C-2*j-1,C+2*j-1),0) for j in range(1,(C-4)//2+1)];vv=[v.get((C-2*j-1,C+2*j-1),0) for j in range(1,(C-4)//2+1)]
 if len(aa)>1:
  from itertools import combinations
  M=max([abs(A) for A,U in zip(aa,vv) if not U]+[abs(A*V-B*U)/(abs(U)+abs(V)) for (A,U),(B,V) in combinations(zip(aa,vv),2) if U or V])
  lo=max(-A/U-M/abs(U) for A,U in zip(aa,vv) if U);hi=min(-A/U+M/abs(U) for A,U in zip(aa,vv) if U)
  assert lo<=hi
  t=(lo+hi)/2;assert max(abs(A+t*U) for A,U in zip(aa,vv))==M
  print('min exact',n,M,'t exact',t,'ratio',float(M/max(map(abs,aa))),flush=True)
  print('n',n,'a/n',list(map(float,[z/n for z in aa[:3]])),'v ratios',[float(z/vv[0]) for z in vv[:3]],'min/n',float(M/n),'v1',vv[0],flush=True)
 return aa,vv
for n in map(int,sys.argv[1:] or ['8','12','16','24','32']):run(n)
