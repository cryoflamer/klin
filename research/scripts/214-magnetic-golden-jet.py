import sympy as s
import mpmath as m
x,y,a,b=s.symbols('x y a b')
L=2*a*x*y+3*b*x*x*y+(3*b-4*a*a)*x*y*y
def tr(e):
    return s.Add(*(c*x**i*y**j for (i,j),c in s.Poly(s.expand(e),x,y).terms() if i+j<=3))
for extra in [0,1]:
    U,V=x,y
    G=(y+L+extra*x*y*y,-x+L+extra*x*x*y)
    for _ in range(4):
        U,V=(tr(g.subs({x:U,y:V},simultaneous=True)) for g in G)
    print('symbolic',extra,s.factor(U-x),s.factor(V-y))
def maps(rho):
    h=m.sqrt(rho*rho-m.mpf('.25')); t0=1/(2*rho); c0=h/rho; a=m.asin(t0)
    def F(x,y):
        t=m.sin(a+x);u=(1-rho*t-1j*rho*m.cos(a+x))*m.exp(1j*y);w=1-u
        tn=(1+rho*rho-abs(w)**2)/(2*rho);de=m.atan2(rho*m.sqrt(1-tn*tn),1-rho*tn)
        return m.asin(tn)-a,m.arg(w)-de
    def f(z):return (m.sin(a+z)-t0)/c0
    def finv(p):return m.asin(t0+c0*p)-a
    def H(x,y):
        z=finv(f(x+y)-f(x));return z,z-x-y
    return F,H,1/h**2-2
def four(g,x,y):
    for _ in range(4):x,y=g(x,y)
    return x,y
m.mp.dps=60
for rho in map(m.mpf,['.55','.6','.8',str(m.sqrt(3)/2),'1','2','10']):
    F,H,k=maps(rho)
    e=m.mpf('1e-9');x,y=e,2*e
    X,Y=F(x,y);U,V=H(x,y);xx,yy=four(F,x,y);uu,vv=four(H,x,y)
    print(m.nstr(rho,8),'delta',m.nstr((X-U)/(x*y*y),9),m.nstr((Y-V)/(x*x*y),9),'kappa',m.nstr((xx-x)/(x*x*y),12),m.nstr(-(yy-y)/(x*y*y),12),'CHM',m.nstr((uu-x)/(x*x*y),12),'pred',m.nstr(k,12))
m.mp.dps=80
F,_,_=maps(m.sqrt(3)/2)
for e in map(m.mpf,['1e-3','1e-4','1e-5','1e-6','1e-7']):
    x,y=four(F,e,2*e)
    print(m.nstr(e,3),m.nstr((x-e)/e**5,16),m.nstr((y-2*e)/e**5,16))
