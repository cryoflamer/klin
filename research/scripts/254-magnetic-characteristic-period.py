import mpmath as m
from fractions import Fraction as Q
m.mp.dps=55

# Pochhammer: loops about 0,1, then inverse loops about 0,1.
# Branch logs tracked by winding integers on straight links and circles.
def period(D, i):
    a=m.mpf(3*i+1-D)/6
    b=m.mpf(2*D+1-3*i)/6
    I=m.mpc(0)
    k=l=0
    base=m.mpf('.5')
    R=m.mpf('.25')
    def f(z,L,M):
        return m.exp((a-1)*L+(b-1)*M)
    for center,sgn in [(0,1),(1,1),(0,-1),(1,-1)]:
        edge=R if center==0 else 1-R
        phase=m.exp(2j*m.pi*((a-1)*k+(b-1)*l))
        I+=phase*m.quad(lambda z:f(z,m.log(z),m.log(1-z)),[base,edge])
        if center==0:
            def integrand(t):
                z=R*m.exp(1j*t)
                return f(z,m.log(R)+1j*t+2j*m.pi*k,m.log(1-z)+2j*m.pi*l)*1j*z
            I+=m.quad(integrand,[0,sgn*m.pi,sgn*2*m.pi])
            k+=sgn
        else:
            def integrand(t):
                z=1-R*m.exp(1j*t)
                return f(z,m.log(z)+2j*m.pi*k,m.log(R)+1j*t+2j*m.pi*l)*1j*(z-1)
            I+=m.quad(integrand,[0,sgn*m.pi,sgn*2*m.pi])
            l+=sgn
        phase=m.exp(2j*m.pi*((a-1)*k+(b-1)*l))
        I+=phase*m.quad(lambda z:f(z,m.log(z),m.log(1-z)),[edge,base])
    assert k==l==0
    return I

def beta(D,i):
    return m.beta(m.mpf(3*i+1-D)/6,m.mpf(2*D+1-3*i)/6)

def check():
    err=m.mpf(0)
    errabs=m.mpf(0)
    for D in (8,10,12,14,16,18,24,32):
        z=period(D,0)
        a=m.mpf(1-D)/6
        b=m.mpf(2*D+1)/6
        ref=4*abs(m.sin(m.pi*a)*m.sin(m.pi*b)*beta(D,0))
        errabs=max(errabs,abs(abs(z)/ref-1))
        lam=Q(1)
        ls=[lam]
        for i in range(0,D,2):
            lam*=Q(3*i+1-D,2*D-3*i-5)
            ls.append(lam)
        for i in range(4,D//2+1,2):
            p=period(D,i)/z
            q=m.mpf(ls[i//2].numerator)/ls[i//2].denominator
            err=max(err,abs(p-q))
        print(D,'period |C|',m.nstr(abs(z)*2/3,15),'normalized error max',m.nstr(err,6),flush=True)
    print('max errors',m.nstr(err,10),m.nstr(errabs,10))
    assert err<m.mpf('1e-40') and errabs<m.mpf('1e-40')
    for D in (8,10,12,14,16,18,24,32,64,128,256):
        a=m.mpf(1-D)/6
        b=m.mpf(2*D+1)/6
        C=8*m.sqrt(m.pi)/3*2**(m.mpf(D-1)/3)*abs(m.sin(m.pi*b))*m.gamma(b)/m.gamma(m.mpf(D+2)/3)
        ref=m.mpf(8)/3*abs(m.sin(m.pi*a)*m.sin(m.pi*b)*beta(D,0))
        assert abs(C/ref-1)<m.mpf('1e-50')
        print(D,m.nstr(C,12),m.nstr(C*m.sqrt(D)/2**(m.mpf(D)/3),12))

if __name__=='__main__':
    check()
