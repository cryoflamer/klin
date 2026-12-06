"""Symbolic proof of the fixed-offset asymptotic, MAG-026.
Run next to MAG-022-symbolic-sensitivity.py.
Optional --exact-check verifies five fixed-offset limits with the full stencil.
No interpolation; all Laurent coefficients belong to QQ(k).
"""
import sympy as s
from functools import lru_cache
from pathlib import Path
import sys
source=Path(__file__).with_name('MAG-022-symbolic-sensitivity.py').read_text()
source=source.replace("s.factor(facratio(D,a-4)/","s.factor(s.sympify(facratio(D,a-4))/")
exec(source.split('@lru_cache(None)\ndef axis(')[0])
k=s.symbols('k',integer=True,nonnegative=True)
from sympy import QQ
F=QQ.frac_field(k)
zero=F.zero;one=F.one

# Laurent polynomials in m, with exact coefficients in QQ(k).
def add(*xs):
 out={}
 for x in xs:
  for d,a in x.items():out[d]=out.get(d,zero)+a
 return {d:a for d,a in out.items() if a}
def neg(x):return {d:-a for d,a in x.items()}
def trim(x,lo):return {d:a for d,a in x.items() if d>=lo and a}
def mul(x,y,lo=-10):
 out={}
 for d,a in x.items():
  for e,b in y.items():
   if d+e>=lo:out[d+e]=out.get(d+e,zero)+a*b
 return {d:a for d,a in out.items() if a}
def scale(x,a):return {d:c*F.convert(a) for d,c in x.items() if c*a}
def poly(e):return {i[0]:F.from_sympy(a) for i,a in s.Poly(e,m).terms() if a}
def recip(x):
 d=max(x);a=x[d];b=x.get(d-1,zero)/a;c=x.get(d-2,zero)/a
 return {-d:one/a,-d-1:-b/a,-d-2:(b*b-c)/a}
def quotient(x,y,lo):return mul(x,recip(y),lo)
def coeff(x,d):return F.to_sympy(x.get(d,zero))

# Logarithm of the binomial ratio: first two inverse powers of m.
A=lambda z:z*(z+1)/2
B=lambda z:-z*(z+1)*(2*z+1)/12
@lru_cache(None)
def br2(a,b):
 a=s.Integer(a);b=s.sympify(b)
 l1=A(a)-A(s.Integer(4))-2*(A(b)+A(a-b)-2*A(s.Integer(2)))
 l2=B(a)-B(s.Integer(4))-4*(B(b)+B(a-b)-2*B(s.Integer(2)))
 lead=s.Integer(2)**(a-4)
 return {0:F.from_sympy(lead),-1:F.from_sympy(s.expand(lead*l1)),-2:F.from_sympy(s.expand(lead*(l2+l1*l1/2)))}

@lru_cache(None)
def axis2(a,h,b):
 def zpower(e,p):return add(*(scale(br2(e,s.expand(b-i)),z) for (i,j),z in s.Poly(p,u,v).terms()))
 def zz(e,l,p):
  if l==0:return zpower(e,p)
  if l==2:return mul(poly(m+e),zpower(e-1,p*z3))
  if l==3:return mul(poly(m+e),zpower(e-1,p*z4))
  return {}
 val={}
 for l in range(h+1):
  if h-l>=1:val=add(val,zz(a,l,hom(coef,h-l-1)))
  val=add(val,neg(mul(poly(m+a),zz(a-1,l,hom(Lz,h-l)))))
 return val

# Only the upper three possible powers are needed in each layer.
branches=set()
@lru_cache(None)
def p2(a,b):
 b=s.expand(b);i=c+b
 if (a-int(b.subs(k,0)))%2:return {}
 lo=a
 if a==-1:
  return mul(quotient(poly(-(m-i)*6*(i-1)*(m-1-i)),poly((m+2)*(m+1)*(m-2*i)),lo),br2(2,b+1),lo)
 if a==0:return quotient(neg(res2(0,b-1,0)),poly(i),lo)
 if a==1:
  branches.add(b)
  if b.subs(k,1)<1:return {}
  assert b.subs(k,1)>1,(b,'center boundary')
  return quotient(neg(res2(1,b-1,1)),poly(i),lo)
 if a==2:return quotient(neg(res2(2,b-1,2)),poly(i),lo)
 raise ValueError(a)

@lru_cache(None)
def con2(a,h,b):
 val={};n=a+h-1;lo=a+h+1
 for bb in (b,n-b):
  for l,pp in ks[h].items():
   bi=s.expand(bb-l);pv=p2(a,bi)
   if pv:val=add(val,mul(pv,poly(pp.subs({I:c+bi,J:c+a-bi})),lo))
 return trim(val,lo)

@lru_cache(None)
def res2(a,b,last):
 b=s.expand(b);lo=a+1
 val=add(*(con2(t,a-t,b) for t in range(-1,last)))
 if a>=0:val=add(val,axis2(0,a,b))
 if a>=1:val=add(val,mul(quotient(poly(m*(m-3)),poly(6*(m+1)),-1),axis2(1,a-1,b),lo))
 return trim(val,lo)

r=res2(3,1-2*k,3)
assert branches=={1-2*k,1+2*k}
print('branches',sorted(map(str,branches)))
assert coeff(r,6)==0 and coeff(r,5)==0
assert s.simplify(coeff(r,4)+5*(19*k+2)/(82944*(2*k+1)))==0
print('r6',coeff(r,6),'r5',coeff(r,5),'r4',s.factor(coeff(r,4)))
# db_(m+3)=-m^3/648+O(m^2) and the axis contribution.
r=add(r,mul({3:F.convert(-s.Rational(1,648))},axis2(3,0,1-2*k),4))
assert coeff(r,6)==0 and coeff(r,5)==0
V=s.factor(-16*coeff(r,4))
assert s.simplify(V-(31*k-22)/(5184*(2*k+1)))==0
G=s.factor(V-V.subs(k,k+1))
assert s.simplify(G+s.Rational(25,1728)/((2*k+1)*(2*k+3)))==0
print('V',V,'G',G)
print('PASS: symbolic k>=1')
# j=0 follows from MAG-022 and V_1; optional full exact checks.
if '--exact-check' in sys.argv:
 ns={}
 code=source[:source.index('for b in (-1,1):')]+source[source.index("x=s.symbols('x'); T1"):source.index('bweight=s.factor')]
 exec(code,ns)
 for jj in (0,1,2,5,6):
  C0,D0,m0=ns['C'],ns['D'],ns['m']
  i=C0-2*jj;b=1-2*jj
  bw=(i-2)*(D0-i-2)/(C0-2)**2*ns['br'](4,2-2*jj)
  R=s.factor(-4*(ns['res'](3,-1,b,3)+ns['dm3']*ns['axis'](3,0,b))/(i*(D0-i)*bw))
  val=s.limit(R/m0**2,m0,s.oo)
  assert val==s.Rational(31*jj-22,5184*(2*jj+1))
  print('full exact limit',jj,val)
 print('PASS: five full stencil limits')
