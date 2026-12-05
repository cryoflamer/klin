import mpmath as mp
import json
mp.mp.dps=75
k=mp.mpf('1.5')

def F(z):
    q,p=z; P=k*mp.sin(q)-p
    assert abs(P)<1
    d=mp.sqrt(1-P*P)
    return mp.matrix([2*mp.asin(P)-q,P]),mp.matrix([[2*k*mp.cos(q)/d-1,-2/d],[k*mp.cos(q),-1]])

def iterate(z,n,record=False):
    M=mp.eye(2); tr=[z]
    for _ in range(n):
        z,A=F(z); M=A*M
        if record: tr.append(z)
    return z,M,tr

def residual(q,p):
    z=mp.matrix([q,p]); return iterate(z,5)[0]-z
s=mp.findroot(residual,('-.590749605','0'),tol=mp.mpf('1e-68'))
_,M,orbit=iterate(s,5,True)
trM=M[0,0]+M[1,1]
lam=(trM+mp.sqrt(trM**2-4))/2
print('trace',mp.nstr(trM,42),'saddle closure',mp.nstr(mp.norm(orbit[-1]-s,mp.inf),8))
v=mp.matrix([M[0,1],lam-M[0,0]]);v=v/mp.norm(v)
if v[0]>0:v=-v
R=lambda z:mp.matrix([-z[0],z[1]-k*mp.sin(z[0])])
def audit(z):
    q,p=z; Q=mp.sqrt(1-p*p); V=mp.matrix([-mp.cos(q),-mp.sin(q)]); N=mp.matrix([-V[1],V[0]])
    w=mp.matrix([-k,0])+p*N-Q*V; h=1-mp.fdot(w,w); B=mp.fdot(w,V)
    assert h>0
    L=-B+mp.sqrt(B*B+h); assert 0<L<2*Q
    normal=w+L*V; vel=V-2*mp.fdot(V,normal)*normal;vel[0]*=-1;normal[0]*=-1
    P=mp.fdot(normal,mp.matrix([-vel[1],vel[0]])); zz,_=F(z)
    err=max(abs(P-zz[1]),mp.norm(vel-mp.matrix([-mp.cos(zz[0]),-mp.sin(zz[0])]),mp.inf))
    return h,min(L,2*Q-L),err

def ss(x):return mp.nstr(x,42)
print('saddle',list(map(ss,s)),'lambda',ss(lam),'v',list(map(ss,v)))
print('reversor maps saddle to phase',min(range(5),key=lambda i:mp.norm(R(s)-orbit[i])),ss(min(mp.norm(R(s)-o) for o in orbit[:5])))
rows=[];t=mp.mpf('4.16506818')
for extra in [0,3,6,9,12]:
    eps=mp.mpf('1e-7')/lam**extra;n=5*(11+extra)
    def fun(t):return iterate(s-eps*t*v,n)[0][0]
    t=mp.findroot(fun,(t-mp.mpf('0.000001'),t+mp.mpf('0.000001')),tol=mp.mpf('1e-58'))
    start=s-eps*t*v;z,B,tr=iterate(start,n,True)
    u=B*v;u=u/mp.norm(u);w=mp.matrix([[-1,0],[-k*mp.cos(z[0]),1]])*u
    angle=abs(u[0]*w[1]-u[1]*w[0])/mp.norm(w)
    end,_,tr2=iterate(z,n,True)
    aud=[audit(zz) for zz in tr[:-1]+tr2[:-1]+orbit[:-1]]
    row=dict(extra=extra,n=n,eps=ss(eps),t=ss(t),q=ss(z[0]),p=ss(z[1]),sin_angle=ss(angle),dist_orbit=ss(min(mp.norm(z-o) for o in orbit[:5])),reflection_return_error=ss(mp.norm(end-R(start),mp.inf)),disk=ss(min(a[0] for a in aud)),flight=ss(min(a[1] for a in aud)),ray_error=ss(max(a[2] for a in aud)),start_distance=ss(mp.norm(start-s)),max_p=ss(max(abs(zz[1]) for zz in tr+tr2)))
    print(row,flush=True);rows.append(row)
for dt in ['-1e-8','1e-8']:
    u=mp.mpf(dt)+t
    z,_,traj=iterate(s-eps*u*v,n,True)
    aud=[audit(zz) for zz in traj[:-1]]
    print('bracket',dt,'q',ss(z[0]),'p',ss(z[1]),'disk',ss(min(a[0] for a in aud)),'flight',ss(min(a[1] for a in aud)))
print('angle_deg',ss(mp.degrees(mp.asin(mp.mpf(rows[-1]['sin_angle'])))))
print('mpmath',mp.__version__)
