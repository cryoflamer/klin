import sympy as s
import mpmath as m
x,y=s.symbols('x y'); H=x*x*y*y*(x*x+y*y)/8; P=x**3*y**5-x**5*y**3
br=lambda a,b:s.expand(s.diff(a,x)*s.diff(b,y)-s.diff(a,y)*s.diff(b,x))
A=br(H,P);B=br(A,P)/2

def ell(H,D):
    w=s.S.One;v=0;p=s.Poly(H,x,y)
    for i in range(0,D+1,2):
        v+=w*p.coeff_monomial(x**i*y**(D-i));w*=s.Rational(3*i+1-D,2*D-3*i-5)
    return v
assert ell(A,12)==0 and ell(B,18)==-s.Rational(8976,38285)
a=s.Rational(1-18,6);b=s.Rational(2*18+1,6);ratio=b*(b+1)/((a-1)*(a+b))
assert ell(B,18)==s.Rational(40,3)*ratio*ell(A*A,24)
u1=-s.Rational(4,3)*A;u2=s.Rational(152,9)*A*A-s.Rational(4,3)*B
assert s.expand(s.Rational(3,4)*u2+s.Rational(15,8)*u1*u1+12*A*u1+B)==0
print('SymPy',s.__version__,'A=',A,'B=',B,'ellB=',ell(B,18),'ellA2=',ell(A*A,24),'C24/C18=',ratio,flush=True)
m.mp.dps=65

def chm(q,Q,e):
    def F(t):return t*t/2-t**3/12+t**4/48+e*t**6/6
    return 2*F((q+Q)/2)-(F(q)+F(Q))/2

def mag(q,Q,e):
    rho=m.sqrt(3)/2+e; c=m.sqrt(1-1/(4*rho*rho));b=1/(2*rho)
    def W(L):return rho*m.asin(L/(2*rho))+L/2*m.sqrt(1-L*L/(4*rho*rho))
    L=m.sqrt(3+2*m.cos(q-Q)-2*m.cos(q)-2*m.cos(Q))
    return (W(L)-W(1)+b*(m.sin(Q-q)-m.sin(Q)+m.sin(q)))/c

def advance(S,q,p,e):
    # S12 at 0 is +1/2 for CHM, +1 for magnetic.
    Q=m.findroot(lambda Q: m.diff(lambda t:S(t,Q,e),q)+p,(-p,-p+m.mpf('.001')),tol=m.mpf('1e-60'))
    P=m.diff(lambda t:S(q,t,e),Q)
    return Q,P

def ret(S,q,p,e):
    z=[q]; act=m.mpf(0)
    for _ in range(4):
        Q,P=advance(S,q,p,e);act+=S(q,Q,e);z.append(Q);q,p=Q,P
    return q,p,act,z

def mid(S,u,v,e,shear=False):
    def F(q,p):
        if not shear:return ret(S,q,p,e)
        # C_e:(q,p)->(q,p-e*q^3), generator q^4/4
        Q,P,A,z=ret(S,q,p+e*q**3,m.mpf(0))
        return Q,P-e*Q**3,A-e*(Q**4-q**4)/4,z
    def eq(q,p):
        Q,P,_,_=F(q,p);return (q+Q)/2-u,(p+P)/2-v
    q,p=m.findroot(eq,(u,v),tol=m.mpf('1e-59'))
    Q,P,A,z=F(q,p)
    return v*(Q-q)-A,(q,p,Q,P),z

errp=errc=errgrad=m.mpf(0);h=m.mpf('1e-17')
for S in [chm,mag]:
    for u,v in [(m.mpf('.013'),m.mpf('.021')),(m.mpf('-.017'),m.mpf('.011'))]:
        K,(q,p,Q,P),z=mid(S,u,v,m.mpf(0))
        fd=(mid(S,u,v,h)[0]-mid(S,u,v,-h)[0])/(2*h)
        rhs=-sum(m.diff(lambda e:S(a,b,e),m.mpf(0)) for a,b in zip(z,z[1:]))
        errp=max(errp,abs(fd-rhs))
        fd=(mid(S,u,v,h,True)[0]-mid(S,u,v,-h,True)[0])/(2*h)
        errc=max(errc,abs(fd-(Q**4-q**4)/4))
        Ku=(mid(S,u+h,v,m.mpf(0))[0]-mid(S,u-h,v,m.mpf(0))[0])/(2*h)
        Kv=(mid(S,u,v+h,m.mpf(0))[0]-mid(S,u,v-h,m.mpf(0))[0])/(2*h)
        errgrad=max(errgrad,abs(Ku+(P-p)),abs(Kv-(Q-q)))
        print(S.__name__,m.nstr(u),m.nstr(v),'K',m.nstr(K,15),flush=True)
print('mpmath',m.__version__,'max parameter, conjugacy, midpoint derivative errors',*[m.nstr(z,12) for z in (errp,errc,errgrad)])
assert max(errp,errc,errgrad)<m.mpf('1e-29')
