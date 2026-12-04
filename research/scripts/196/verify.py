import json, sys
import mpmath as m
m.mp.dps=60

def stat(x,k,sign):
    u=(x+sign*m.sqrt(x*x-18*k))/(3*k)
    return u,-3*u+k*u**3/2

def diff(x):return stat(x,4,1)[1]-stat(x,2,-1)[1]
z=m.findroot(lambda z:2*z**3-6*z*z+3*z-1, (2,3))
a=m.sqrt((z-1)/(z*(2*z-1))); b=z*a
xr=3/a+3*a
assert abs(diff(xr))<m.mpf('1e-55')
assert abs(stat(xr,2,-1)[0]-a)<m.mpf('1e-55')

def area(k,delta):
    x=m.sqrt(18*k)+delta
    # Isolated newborn lobe before reconnection; radial bounds at its own saddle energy.
    sign=-1 if k==2 else 1
    u,e=stat(x,k,sign); other=x/k-2*u
    lo,hi=sorted([u,other])
    # k(theta)=3-sin(6theta); angular fraction h>e, or h<e.
    def frac(v):
        # h(v,k)-e = -(k-k0)*v^3-k0*(v-u)^2*(v-other)
        q=-k*(v-u)**2*(v-other)/v**3
        # Stable small-angle fraction near k=2 or k=4
        z=max(0,min(1,q/2 if k==2 else -q/2))
        return 2*m.asin(m.sqrt(z))/m.pi
    A=m.pi/6*m.quad(frac,[lo,(lo+hi)/2,hi])
    u0=m.sqrt(m.mpf(2)/k)
    coeff=12*m.sqrt(3)/5*m.sqrt(k/(18*u0**3))*(2*u0/(3*k))**m.mpf('1.25')
    return A,coeff
fmt=lambda x:m.nstr(x,48)
rows=[]
for k in [2,4]:
    for delta in map(m.mpf,['.001','.0001','.00001','.000001']):
        A,C=area(k,delta); ratio=A/(C*delta**m.mpf('1.25'))
        rows.append(dict(k=k,delta=fmt(delta),area=fmt(A),coeff=fmt(C),ratio=fmt(ratio)))
        print(k,fmt(delta),fmt(A),fmt(C),fmt(ratio))
# direct six-hit field validation, fixed canonical chart of 185; d<0.
c=3*m.sqrt(3)/128
checks=[]
for xi in map(m.mpf,['7','8.6','9']):
    for lam in map(m.mpf,['.01','.003','.001']):
        eta=1+(32*c/3)*xi*lam**2
        D=(eta-1+m.sqrt((eta-1)**2+3*eta))/2-c*lam**4
        q,p=m.mpf('.25'),m.mpf('.4'); x,y=2*lam*q,lam*(q+p/2)
        for i in range(6):
            b0=y-D*m.sin(x)/2
            x=x+(-2 if i%2==0 else 2)*m.asin(b0/(1 if i%2==0 else eta))
            y=b0-D*m.sin(x)/2
        def h(q,p):
            u=q*q+p*p
            return -6*u+xi*u*u+6*q**5*p-20*q**3*p**3+6*q*p**5-3*u**3
        act=[(x/(2*lam)-q)/(c*lam**4),((2*y-x)/lam-p)/(c*lam**4)]
        tar=[m.diff(lambda p:h(q,p),p),-m.diff(lambda q:h(q,p),q)]
        err=max(abs(a-b) for a,b in zip(act,tar))
        checks.append(dict(xi=fmt(xi),lam=fmt(lam),eta=fmt(eta),D=fmt(D),actual=list(map(fmt,act)),target=list(map(fmt,tar)),error=fmt(err)))
        print('field',xi,lam,fmt(err))
print('reconnection',fmt(xr),fmt(z),fmt(stat(xr,2,-1)[1]))
print(sys.version,m.__version__)
with open('results.json','w') as f:json.dump(dict(xr=fmt(xr),z=fmt(z),energy=fmt(stat(xr,2,-1)[1]),rows=rows,checks=checks),f,indent=2);f.write('\n')
