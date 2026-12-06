"""Exact two-index response, edge checks and uniform norm diagnostics.
Run next to MAG-022-symbolic-sensitivity.py.
Optional argument: path to MAG-021 exact slopes log.
No fit; symbolic arithmetic in QQ(m,k).
"""
from pathlib import Path
from fractions import Fraction as Fr
from math import comb,log,sqrt,pi
import re,sys
src=Path(__file__).with_name('MAG-022-symbolic-sensitivity.py').read_text()
exec(src[:src.index('@lru_cache(None)\ndef axis(')])
k=s.symbols('k',integer=True,positive=True)
from sympy import QQ
F=QQ.frac_field(m,k)
zero=F.zero
cv=F.from_sympy
b0=2-2*k;i0=c+b0
@lru_cache(None)
def br(a,b):
    b=s.expand(b)
    if b.coeff(k)==2:b=s.expand(a-b)
    assert b.coeff(k)==-2,b
    d=int(b-b0);e=int(a-4-d)
    def fr(x,n):return rising(x+1,n) if n>=0 else s.S.One/falling(x,-n)
    return cv(s.sympify(fr(D,a-4)))/cv(fr(i0,d))/cv(fr(D-i0,e))
@lru_cache(None)
def axis(a,h,b):
    def zp(e,pol):return sum((cv(z)*br(e,s.expand(b-i)) for (i,j),z in s.Poly(pol,u,v).terms()),zero)
    def zz(e,l,pol):
        if l==0:return zp(e,pol)
        if l==2:return cv(m+e)*zp(e-1,pol*z3)
        if l==3:return cv(m+e)*zp(e-1,pol*z4)
        return zero
    val=zero
    for l in range(h+1):
        if h-l>=1:val+=zz(a,l,hom(coef,h-l-1))
        val-=cv(m+a)*zz(a-1,l,hom(Lz,h-l))
    return val
used=set()
@lru_cache(None)
def p(a,b):
    b=s.expand(b);i=c+b
    if (a-int(b.subs(k,0)))%2:return zero
    used.add((a,b))
    if a==-1:return cv(-(m-i)*6*(i-1)*(m-1-i)/((m+2)*(m+1)*(m-2*i)))*br(2,b+1)
    if a==0:return -res(0,b-1,0)/cv(i)
    if a==1:
        assert b in (1-2*k,1+2*k),b
        if b.subs(k,1)<1:return zero
        return -res(1,b-1,1)/cv(i)
    if a==2:return -res(2,b-1,2)/cv(i)
    raise ValueError(a)
@lru_cache(None)
def con(a,h,b):
    val=zero;n=a+h-1
    for bb in (b,n-b):
        for l,pol in ks[h].items():
            bi=s.expand(bb-l);pv=p(a,bi)
            if pv:val+=pv*cv(pol.subs({I:c+bi,J:c+a-bi}))
    return val
@lru_cache(None)
def res(a,b,last):
    val=sum((con(t,a-t,b) for t in range(-1,last)),zero)
    if a>=0:val+=axis(0,a,b)
    if a>=1:val+=cv(m*(m-3)/(6*(m+1)))*axis(1,a-1,b)
    return val
r=res(3,1-2*k,3)+cv(-m*(m**3-6*m*m-m+54)/(648*(m+3)))*axis(3,0,1-2*k)
V=s.factor(F.to_sympy(r*cv(-4*(C-2)**2/(i0*(D-i0)*(i0-2)*(D-i0-2)))))
print('V=',V,flush=True)
print('used',sorted((a,str(b)) for a,b in used))
# At i0=4, two formally inadmissible odd basis coefficients vanish,
# and the high even axis coefficient equals 1 before normalization.
assert s.simplify(F.to_sympy(p(0,2*k+2)).subs(m,4*k+4)*s.binomial(4*k+8,4)-1)==0
assert s.simplify(F.to_sympy(p(-1,-2*k-1)).subs(m,4*k+4))==0
assert s.simplify(F.to_sympy(p(-1,2*k+1)).subs(m,4*k+4))==0
num,den=s.fraction(V);poly=s.Poly(num/m**2,m,k)
assert poly.degree(m)==6
assert s.expand(poly.as_expr()).coeff(m,6)==-62*k*k+75*k-22
assert all(b<=8-a for (a,b),v in poly.terms() if a<6)
assert s.expand(den-5184*(2*k-1)*(2*k+1)*(4*k-m)*(4*k+m)*(m+1)*(m+2)*(m+3)*(m+4))==0
assert s.simplify(s.limit(V/m**2,m,s.oo)-(31*k-22)/(5184*(2*k+1)))==0
print('PASS: edge checks and uniform polynomial structure')
if len(sys.argv)>1:
    count=0
    for line in Path(sys.argv[1]).read_text().splitlines():
        if not line.startswith('m '):continue
        mm=int(line.split()[1])
        gg=list(reversed([Fr(int(a),int(b)) for a,b in re.findall(r'MPQ\((-?\d+),\s*(\d+)\)',line)]))
        N=comb(mm+4,(mm+4)//2)
        vs=[V.subs({m:mm,k:j}) for j in range(1,len(gg)+1)]
        assert all((a-b)*N==s.Rational(g.numerator,g.denominator) for a,b,g in zip(vs,vs[1:],gg[1:])),mm
        count+=len(gg)-1
    print('PASS: noncentral slopes',count)
terms=[(a,b,int(v)) for (a,b),v in poly.terms()]
def W(mm,j):
    n=sum(z*mm**a*j**b for a,b,z in terms)
    return -Fr(n,5184*(4*j*j-1)*mm**2*(mm+1)*(mm+2)*(mm+3)*(mm+4))
def sig(mm):
    n=25*mm**8+4*mm**7-1204*mm**6-4112*mm**5+4032*mm**4+6144*mm**3-7168*mm**2+12288*mm-36864
    return -Fr(n,5184*(mm-4)*(mm+1)*(mm+2)*(mm+3)*(mm+4)**2*mm**2)
def profile(mm):
    S=sig(mm);v0=W(mm,1)/(1-Fr(16,mm*mm))+S
    C=(mm+4)//2;q=1.;ss=0.;mx=0.;sq=0.;err=0.
    for j in range(1,(mm-4)//4+1):
        l=2*j-2;q*=(C-l)*(C-l-1)/((C+l+1)*(C+l+2))
        h=(W(mm,j)-(1-Fr(16*j*j,mm*mm))*v0)/(4*Fr(-2,9)*j*S)
        err=max(err,float(mm*abs(h-Fr(27,8*(2*j+1)))))
        p=q*float(h);ss+=abs(p);mx=max(mx,abs(p));sq+=p*p
    print(mm,'l1',ss,'l1-27/32log(m)',ss-27/32*log(mm),'max',mx,'l2',sqrt(sq),'max m*error',err)
for mm in (24,64,256,1024,4096,16384):profile(mm)
print('limit l2',27/8*sqrt(pi*pi/8-1),'max',9/8)
