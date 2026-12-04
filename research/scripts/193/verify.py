import json, sys
import mpmath as m
m.mp.dps=75
c=3*m.sqrt(3)/128
D0=m.sqrt(3)/2

def roots(v):
    k=3+m.cos(v)
    a=m.acos(-m.sqrt(k)/2)/3
    f=2*m.sqrt(2/k)
    return f*m.cos(a-2*m.pi/3),f*m.cos(a)
central=m.quad(lambda v:roots(v)[0],[0,m.pi,2*m.pi])/2
lobe=m.quad(lambda v:roots(v)[1]-roots(v)[0],[0,m.pi,2*m.pi])/12
# Independent integration in u=rho_scaled^2, angular fractions from h=6u-ku^3.
hs=2*m.sqrt(2); us=1/m.sqrt(2); lo,hi=roots(m.pi)
def f(u):
    # fraction with h>hs, k< (6u-hs)/u^3
    z=(6*u-hs)/u**3-3
    return 1-m.acos(max(-1,min(1,z)))/m.pi
central2=m.pi*(lo+m.quad(lambda u:1-f(u),[lo,us]))
lobe2=m.pi/6*m.quad(f,[lo,us,hi])
assert abs(central-central2)<m.mpf('1e-65') and abs(lobe-lobe2)<m.mpf('1e-65')

def direct(q,p,lam):
    D=D0+c*lam**4
    x=2*lam*q;y=lam*(q+p/2)
    for i in range(6):
        b=y-D*m.sin(x)/2
        x=x+(-2 if i%2==0 else 2)*m.asin(b)
        y=b-D*m.sin(x)/2
    return x/(2*lam),(2*y-x)/lam

def h(q,p):
    return 6*(q*q+p*p)+6*q**5*p-20*q**3*p**3+6*q*p**5-3*(q*q+p*p)**3

def fmt(v):return m.nstr(v,65)
rows=[]
for lam in map(m.mpf,['.03','.01','.003','.001']):
    samples=[]
    for q,p in [(m.mpf('.25'),m.mpf('.4')),(m.mpf('.8'),m.mpf('-.7')),(m.mpf('1.2'),m.mpf('.3'))]:
        q1,p1=direct(q,p,lam)
        actual=[(q1-q)/(c*lam**4),(p1-p)/(c*lam**4)]
        target=[m.diff(lambda P:h(q,P),p),-m.diff(lambda Q:h(Q,p),q)]
        err=max(abs(a-b) for a,b in zip(actual,target))
        samples.append(dict(q=fmt(q),p=fmt(p),actual=list(map(fmt,actual)),target=list(map(fmt,target)),error=fmt(err)))
    rows.append(dict(lam=fmt(lam),d=fmt(c*lam**4),samples=samples))
    print('lambda',lam,'max field error',max(m.mpf(s['error']) for s in samples))
vals=dict(central=fmt(central),lobe=fmt(lobe),central_independent=fmt(central2),lobe_independent=fmt(lobe2),central_coeff=fmt(central/m.sqrt(c)),lobe_coeff=fmt(lobe/m.sqrt(c)),total_coeff=fmt((central+6*lobe)/m.sqrt(c)),ratio=fmt(lobe/central),total_lobes_ratio=fmt(6*lobe/central),rows=rows)
print(json.dumps({k:v for k,v in vals.items() if k!='rows'},indent=2));print(sys.version,m.__version__)
with open('results.json','w') as fp:json.dump(vals,fp,indent=2);fp.write('\n')
