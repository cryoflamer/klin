"""Golden magnetic lens: exact periodic branches and independent first-hit audit."""
import numpy as np
import mpmath as mp
from math import atan2, pi, sqrt
mp.mp.dps = 80
J = np.array([[0., -1.], [1., 0.]])
R = D = 1.
O = [np.array([0.,0.]), np.array([1.,0.])]

def intersections(c, o, rho):
    d = c-o; r = np.linalg.norm(d)
    if not abs(1-rho) < r < 1+rho: return []
    a=(r*r+1-rho*rho)/(2*r); n=d/r; b=sqrt(1-a*a)
    return [o+a*n+b*J@n,o+a*n-b*J@n]

def physical(u, rho):
    # Reconstruct the outgoing section point and find actual next impact.
    c = u
    starts = [p for p in intersections(c,O[0],rho)
              if (J@(p-c))@(p-O[0])<0 and np.linalg.norm(p-O[1])<1]
    assert len(starts)==1
    p=starts[0]; a0=atan2(*(p-c)[::-1]); candidates=[]
    for i,o in enumerate(O):
        for q in intersections(c,o,rho):
            a=(atan2(*(q-c)[::-1])-a0)%(2*pi)
            if min(a,2*pi-a)<1e-9: continue
            v=J@(q-c)/rho
            if v@(q-o)>0 and np.linalg.norm(q-O[1-i])<1+1e-12:
                candidates.append((a,i,q,v))
    a,i,q,v=min(candidates,key=lambda t:t[0]); assert i==1
    n=q-O[i]; vout=v-2*(v@n)*n
    return O[1]-q-rho*J@vout,a,q

def F(u,rho):
    w=1-u; r=abs(w); c=(r*r+1-rho*rho)/(2*r)
    return w*(2*c*c-1-2j*c*mp.sqrt(1-c*c))

def iterate(u,rho,n):
    for _ in range(n): u=F(u,rho)
    return u

for rho in map(mp.mpf,['.55','.6','.8','1','2','5','10']):
    h=mp.sqrt(rho*rho-mp.mpf('.25')); u0=mp.mpc('.5',-h)
    maxmp=mp.mpf(0); maxphys=0.; maxstep=0.; maxfixed=0.; minangle=10.; min2=mp.inf; n=0
    for center in [0,1]:
        for j in [-3,-2,-1,1,2,3]:
            x=mp.mpf('.5')+j*min(mp.mpf('.005'),(rho-mp.mpf('.5'))/10)
            u=mp.mpc(x,-mp.sqrt(rho*rho-(x-center)**2))
            maxmp=max(maxmp,abs(iterate(u,rho,4)-u)); min2=min(min2,abs(iterate(u,rho,2)-u))
            v=np.array([float(u.real),float(u.imag)]); v0=v.copy(); hit=[]
            for _ in range(4):
                z=F(mp.mpc(*v),rho); v,a,q=physical(v,float(rho)); hit.append(np.linalg.norm(q)) # O1 is fixed target point on O2 circle in reduced charts
                maxstep=max(maxstep,np.linalg.norm(v-np.array([float(z.real),float(z.imag)])))
                minangle=min(minangle,a); n+=1
            maxphys=max(maxphys,np.linalg.norm(v-v0)); maxfixed=max(maxfixed,max(sorted(hit)[:2]))
    e=mp.mpf('.001'); off=abs(iterate(u0+e,rho,4)-u0-e)
    print('rho',mp.nstr(rho,3),'hits',n,'mp4',mp.nstr(maxmp,5),'ray4',f'{maxphys:.3g}','step',f'{maxstep:.3g}','min2',mp.nstr(min2,5),'off',mp.nstr(off,7),'fixed_hit',f'{maxfixed:.3g}','minangle',f'{minangle:.6g}')
print('versions', np.__version__,mp.__version__)
# Control: field-free CHM, both coordinate axes in xi,eta.
err=mp.mpf(0)
for a in map(mp.mpf,['-.1','-.01','.01','.1']):
    for x,y in [(a,mp.mpf(0)),(mp.mpf(0),a)]:
        x0,y0=x,y
        for _ in range(4):
            X=mp.asin(mp.sin(x+y)-mp.sin(x)); x,y=X,X-x-y
        err=max(err,abs(x-x0),abs(y-y0))
print('zero-field axes max residual',mp.nstr(err,5))
