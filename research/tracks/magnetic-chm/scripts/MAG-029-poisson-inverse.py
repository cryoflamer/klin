"""Exact finite checks of MAG-029; proof in corresponding note."""
from fractions import Fraction as Q
from math import comb
import sympy as s
X,Y=s.symbols('X Y'); k=s.symbols('k', nonzero=True)
def pb(F,G):return s.expand(s.diff(F,X)*s.diff(G,Y)-s.diff(F,Y)*s.diff(G,X))
for a in range(6):
 for b in range(6):
  for c in range(6):
   for d in range(6):
    assert (a*d-b*c)*2 == (c+d)*(a-b)-(a+b)*(c-d)
print('1296 angular coefficient identities PASS')
for D in range(8,257,4):
 C=D//2; N=comb(D,C); A=Q(C*C,(C-2)**2); B=Q(2*D-4,(C-2)**2)
 assert A-B==1 and A+B+2*B/N<8
 for i in range(0,D+1,2):
  q=Q(comb(D,i),N)
  q2=Q(comb(D-2,i-1),comb(D-2,C-1)) if 1<=i<=D-1 else Q(0)
  assert Q((i-2)*(D-i-2),(C-2)**2)*q==A*q2-B*q
print('63 degrees: exact positive-kernel decomposition PASS')
F=X**4*Y**8+X**8*Y**4
for n in range(8,129,4):
 a=n//2;P=X**(a-1)*Y**(a+1)-X**(a+1)*Y**(a-1)
 H=pb(k*X**2*Y**2/2,P)
 assert H==s.expand(2*k*(X**a*Y**(a+2)+X**(a+2)*Y**a))
 D=n+10; C=D//2
 E=lambda j:X**(C-j)*Y**(C+j)+X**(C+j)*Y**(C-j)
 R=lambda j:X**(C-j-1)*Y**(C+j-1)-X**(C+j-1)*Y**(C-j-1)
 bracket=pb(F,P)
 assert s.expand(bracket-(2*n+12)*E(1)-(12-2*n)*E(3))==0
 inv=(n+6)/k*R(1)+s.Rational(6-n,3)/k*R(3)
 assert s.expand(pb(k*X**2*Y**2/2,inv)-bracket)==0
print('31 exact nonlinear bracket/inverse tests PASS, n=8..128')
