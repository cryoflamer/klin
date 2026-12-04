import json, sys
import mpmath as m
m.mp.dps=80
z=m.findroot(lambda z:2*z**3-6*z*z+3*z-1,(2,3))
a=m.sqrt((z-1)/(z*(2*z-1))); b=z*a
xi=3/a+3*a; E=-3*a+a**3
A=xi/2-2*a; B=xi/4-2*b
wa=m.sqrt((a-B)/(A-a)); wb=m.sqrt((b-B)/(A-b))
ka=24*m.sqrt(2)*(b-a)*m.sqrt((A-a)*(a-B))
kb=24*m.sqrt(2)*(b-a)*m.sqrt((A-b)*(b-B))
c=3*m.sqrt(3)/128
w0=m.sqrt(wa*wb)
u=lambda w:(B+A*w*w)/(1+w*w)
def t(w):
    return m.log((w-wa)/(w+wa))/ka-m.log((wb-w)/(wb+w))/kb

def integrand(w):
    return (1+w*w)/(12*m.sqrt(2)*(A-a)*(A-b)*(w*w-wa*wa)*(wb*wb-w*w))
T=2*m.atan(wa)/ka+2*m.atan(1/wb)/kb
exp=2*m.pi*T/c
fmt=lambda x:m.nstr(x,70)
def fc(x):return [fmt(x.real),fmt(x.imag)]
assert 0<B<a<b<A and T<min(m.pi/ka,m.pi/kb)
assert abs(-3*b+2*b**3-E)<m.mpf('1e-75')
checks=[]
for w in [wa+(wb-wa)*m.mpf('.2'),wa+(wb-wa)*m.mpf('.8'),w0+m.j/3,m.mpf('.1')+m.j,m.j*m.mpf('.8')]:
    U=u(w)
    raw=144*(U**6-(E+6*U-xi*U**2+3*U**3)**2)
    fact=1152*(U-a)**2*(U-b)**2*(A-U)*(U-B)
    err=abs(raw-fact)/max(1,abs(fact))
    err2=abs(m.diff(t,w)-integrand(w))/max(1,abs(integrand(w)))
    assert max(err,err2)<m.mpf('1e-74')
    checks.append(dict(w=fc(w),factor_error=fmt(err),derivative_error=fmt(err2)))
paths=[]
for points in [[w0,m.j],[w0,w0+m.j,m.j],[w0,m.mpf('.8')+m.j/2,m.j]]:
    val=sum(m.quad(lambda s:(v-u)*integrand(u+(v-u)*s),[0,1]) for u,v in zip(points,points[1:]))
    err=abs(val-(t(m.j)-t(w0)))
    assert err<m.mpf('1e-74')
    paths.append(dict(points=[fc(x) for x in points],integral=fc(val),error=fmt(err)))
real=[]
for w in [wa+(wb-wa)*m.mpf('.2'),wa+(wb-wa)*m.mpf('.8')]:
    val=m.quad(lambda x:1/(24*m.sqrt(2)*(x-a)*(b-x)*m.sqrt((A-x)*(x-B))),[u(w0),u(w)])
    err=abs(val-(t(w)-t(w0))); assert err<m.mpf('1e-74')
    real.append(dict(w=fmt(w),radial_integral=fmt(val),error=fmt(err)))
# Local singularity: (t(w)-t(i))*u(w)^2 has a finite nonzero limit.
limit=m.diff(t,m.j,2)/2*((B-A)/(2*m.j))**2
loc=[]
for eps in map(m.mpf,['.01','.001','.0001','.00001']):
    w=m.j+eps
    val=(t(w)-t(m.j))*u(w)**2
    loc.append(dict(eps=fmt(eps),value=fc(val),relative_error=fmt(abs(val/limit-1))))
scales=[dict(lam=fmt(l),negative_log10=fmt(exp/l**4/m.log(10))) for l in map(m.mpf,['.48','.4','.3','.1'])]
result=dict(constants={k:fmt(v) for k,v in dict(z=z,a=a,b=b,A=A,B=B,xi=xi,E=E,wa=wa,wb=wb,ka=ka,kb=kb,T=T,c=c,exponent=exp,upper_boundary_a=m.pi/ka,upper_boundary_b=m.pi/kb).items()},w0=fmt(w0),singularity_time=fc(t(m.j)-t(w0)),singularity_limit=fc(limit),checks=checks,paths=paths,real=real,local=loc,scales=scales,python=sys.version,mpmath=m.__version__)
open('results.json','w').write(json.dumps(result,indent=2)+'\n')
print(json.dumps(result['constants'],indent=2));print('complex path max error',max(m.mpf(p['error']) for p in paths));print('real integral max error',max(m.mpf(p['error']) for p in real));print('local limit',fc(limit));print('scales',scales);print(sys.version,m.__version__)
