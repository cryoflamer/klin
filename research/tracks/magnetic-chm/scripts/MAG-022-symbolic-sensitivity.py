"""Symbolic central stencil for MAG-022. No fit to numerical sequence."""
import sympy as s
from functools import lru_cache
u,v,m,j=s.symbols('u v m j'); c=m/2; D=m+4; C=c+2
rat=s.Rational
q=u+u**3/9+u**4/36+u**5/27+u**3*v**2/36
w1=-2*u/3+v/6
w2=-u*v/6+v**2/18
w3=-2*u**3/27+u**2*v/18-2*u*v**2/27+v**3/27
w4=-2*u**4/81-5*u**3*v/162+7*u**2*v**2/162-7*u*v**3/162+2*v**4/81
L=1-(u+v)/3-2*(u*u+v*v-u*v)/9-2*(u**3+v**3)/27-4*(u**4+v**4)/81+2*(u**3*v+u*v**3)/81-2*u*u*v*v/27
coef=-rat(1,3)+2*(u+v)/9-(u*u+2*u*v+v*v)/9+5*(u**3+v**3)/81+(u*u*v+u*v*v)/9
Lz=1-(u+v)/3-2*(u*u+v*v)/9-4*u*v/9-2*(u**3+v**3)/27-(u*u*v+u*v*v)/9
z3=-(u*u*v+u*v*v)/3
z4=-(u**3*v+u*v**3)/9-u*u*v*v/6
def hom(p,n):return sum(a*u**i*v**j for (i,j),a in s.Poly(p,u,v).terms() if i+j==n)
def tr(p,n):return sum(hom(p,k) for k in range(n+1))
def falling(x,k):return s.prod(x-i for i in range(k))
def rising(x,k):return s.prod(x+i for i in range(k))
def binom_small(x,k):return falling(x,k)/s.factorial(k)
@lru_cache(None)
def br(a,b):
    def facratio(x,n):return rising(x+1,n) if n>=0 else s.S.One/falling(x,-n)
    return s.factor(facratio(D,a-4)/(facratio(C,b-2)*facratio(C,a-b-2)))
# br(a,b)=binom(m+a,c+b)/binom(m+4,c+2).
I,J=s.symbols('I J')
wp=[1,w1*J,w2*J+binom_small(J,2)*w1**2,w3*J+2*binom_small(J,2)*w1*w2+binom_small(J,3)*w1**3,w4*J+binom_small(J,2)*(2*w1*w3+w2**2)+3*binom_small(J,3)*w1*w1*w2+binom_small(J,4)*w1**4]
swap=lambda p:p.xreplace({u:v,v:u})
au=tr(L*swap(s.diff(q,u)),4); av=tr(-L*swap(s.diff(q,v)),4)
ks=[]
for h in range(5):
    K={}
    for l in range(h+1):
        for (p,r),a in s.Poly(wp[l],u,v).terms():
            for (b,d),z in s.Poly(hom(au,h-l),u,v).terms(): K[p+b-1]=K.get(p+b-1,0)+a*z*(I+p)
            for (b,d),z in s.Poly(hom(av,h-l),u,v).terms(): K[p+b]=K.get(p+b,0)+a*z*(J+r)
            if h-l>=1:
                for (b,d),z in s.Poly(hom(-coef,h-l-1),u,v).terms(): K[p+b]=K.get(p+b,0)+a*z
    ks.append({k:s.factor(z) for k,z in K.items() if z!=0})
@lru_cache(None)
def axis(a,h,b):
    d=m+a
    def zpower(e,pol):
        return sum(z*br(e,b-i) for (i,j),z in s.Poly(pol,u,v).terms())
    def zz(e,l,pol):
        if l==0:return zpower(e,pol)
        if l==2:return (m+e)*zpower(e-1,pol*z3)
        if l==3:return (m+e)*zpower(e-1,pol*z4)
        return 0
    val=0
    for l in range(h+1):
        if h-l>=1: val+=zz(a,l,hom(coef,h-l-1))
        val-=d*zz(a-1,l,hom(Lz,h-l))
    return s.factor(val)
used=set()
@lru_cache(None)
def p(a,b):
    i=c+b; d=m+a
    if (a-b)%2:return 0
    used.add((a,b))
    if a==-1:
        return s.factor(-(m-i)*6*(i-1)*(m-1-i)*br(2,b+1)/((m+2)*(m+1)*(m-2*i)))
    if a==0:return s.factor(-res(0,-1,b-1,0)/i)
    if a==1:
        if b<1:return 0
        return s.factor(-res(1,-1,b-1,1)/(i*(2 if b==1 else 1)))
    if a==2:return s.factor(-res(2,-1,b-1,2)/i)
    raise ValueError(a)
@lru_cache(None)
def contribution(a,h,b):
    n=a+h-1
    val=0
    for bb in (b,n-b):
        for l,poly in ks[h].items():
            bi=bb-l
            pv=p(a,bi)
            if pv: val+=pv*poly.subs({I:c+bi,J:c+a-bi})
    return s.factor(val)
@lru_cache(None)
def res(a,lo,b,last):
    val=sum(contribution(t,a-t,b) for t in range(lo,last))
    if a>=0:val+=axis(0,a,b)
    if a>=1:val+=m*(m-3)/(6*(m+1))*axis(1,a-1,b)
    return s.factor(val)
for b in (-1,1):print('E norm',b,s.factor(res(3,-1,b,3)))
x=s.symbols('x'); T1=-rat(1,6);T2=-rat(1,18);T3=rat(1,216)
dm1=m*(m-3)/(6*(m+1))
f2=m*T2+binom_small(m,2)*T1**2+dm1*(m+1)*T1
f3=m*T3+2*binom_small(m,2)*T1*T2+binom_small(m,3)*T1**3+dm1*((m+1)*T2+binom_small(m+1,2)*T1**2)
dm3=s.factor(-rat(2,3)*(m+2)/(m+3)*f2-f3)
print('b_m+3',dm3)
bweight=s.factor((C-4)*C/(C-2)**2*br(4,0))
Ecen=res(3,-1,1,3)+dm3*axis(3,0,1)
Enear=res(3,-1,-1,3)+dm3*axis(3,0,-1)
G=s.factor(-4*Ecen/C**2+4*Enear/((C-2)*(C+2)*bweight))
print('G normalized',G)
P=s.factor(-G*5184*(m-4)*(m+1)*(m+2)*(m+3)*(m+4)**2)
print('shift12',s.Poly(P.subs(m,x+12),x))
print('asymptotic',s.series(G/m**2,m,s.oo,4))
expected=['1246/1215','-271447/96','-1176177002/10935','-63285392261/21384','-96302513308/1365','-16052633561191/10368','-2792039622223370/86751','-587190611176631/912','-1104130898659926020/88209','-7095035369347074331/29808','-206679210989941902772/46475','-2149398669624176793223/26244','-136537914830579862844552/91611','-1278484893981822210927991/47616','-1852247356271190452625257486/3862485','-2974739313028747929664376741/349920']
for mm,ss in zip(range(8,69,4),expected):
    assert G.subs(m,mm)*s.binomial(mm+4,(mm+4)//2)==s.Rational(ss)
assert all(a>0 for a in s.Poly(P.subs(m,x+12),x).all_coeffs())
assert s.limit(G/m**2,m,s.oo)==-rat(25,5184)
print('offsets',{a:sorted(b for aa,b in used if aa==a) for a in [-1,0,1,2]})
print('PASS: 16 exact values including new m=68; positive shifted polynomial and limit')
