import sympy as s
from itertools import product
t,a,b,d=s.symbols('t a b d');k=2*t*t;c=k-1
f={2:a,3:4*k*a*a/(3*(2*k-1)),4:b,5:d}
P={(1,1):s.Rational(1,2),(1,-1):s.Rational(1,2)}
def mul(A,B,N):
 D={}
 for (i,j),v in A.items():
  for (l,m),w in B.items():
   if i+l<=N:D[i+l,j+m]=D.get((i+l,j+m),0)+v*w
 return D
for n in range(2,6):
 W={ij:v*s.chebyshevt(abs(ij[1]),t) for ij,v in P.items()};R={};V=P;Z=W
 for r in range(2,n+1):
  V=mul(V,P,n);Z=mul(Z,W,n)
  for j in range(-n,n+1):
   if (n,j) in V:R[j]=R.get(j,0)+f[r]*(2*s.chebyshevt(abs(j),t)*Z.get((n,j),0)-k*V[n,j])
 if n==5:
  Q=s.factor(32*R[1]/(1-c*c)**s.Rational(3,2));print('gamma',Q);print('numerator',s.factor(32*R[1]));break
 for j in range(0,n+1):
  if j%2!=n%2:continue
  v=s.factor(R.get(j,0))
  if j==1:assert v==0;continue
  p=s.factor(-v/(s.chebyshevt(j,c)-c));P[n,j]=P[n,-j]=p;print(n,j,p)
