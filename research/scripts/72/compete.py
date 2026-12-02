import numpy as np
from scipy.optimize import brentq
import scipy
b=.1403489895801544; d=.0694989324187325; k=.9149913135443741; c=10.41567185825529
ag=np.arccos((1-np.sqrt(7))/2)/2
Rcoef=np.sqrt(c/(2*b)); dc=4*d*Rcoef**3/k
print('r0/sqrt(eps)',Rcoef,'delta_c/eps^1.5',dc)
def pars(a):return 1/np.tan(a),1/np.tan(2*a),1/(8*np.sin(a)**3*np.cos(a))
def setup(eps,ratio):
    delta=ratio*dc*eps**1.5
    def data(a):
        pp=[pars(a+delta),pars(np.pi-a+delta)]; A,B,C=pp[0];D,E,F=pp[1]
        u=np.sqrt((A-D)/(4*C+B-4*F-E)); P=(4*C+B)*u*u-A
        J=np.eye(2)
        for j,(_,B,C) in enumerate(pp):
            w=(-1)**j*u; v=-w; D=(2*j-1)/(4*C*u); l=np.array([[1-2*D*B*w,D],[-2*B*w+2*B*v*(1-2*D*B*w),1+2*B*v*D]])
            J=l@J
        return pp,u,P,J
    a=brentq(lambda a:np.trace(data(a)[3])+1,ag-.01,ag+.01,xtol=1e-15)
    pp,u,P,J=data(a+eps); co=np.trace(J)/2; si=np.sqrt(1-co*co); l=np.sqrt(J[0,1]/si); mm=(co-J[0,0])/(si*l); S=np.array([[l,0],[mm,1/l]]); Si=np.linalg.inv(S); center=np.array([u,P]); r0=Rcoef*np.sqrt(eps)
    def G(z,jac=False):
        z=center+S@z; J=np.eye(2)
        for j in range(6):
            A,B,C=pp[j%2]; Q,P=z; f=P+A-B*Q**2; D=(2*(j%2)-1)/(2*C*np.sqrt(f/C)); v=Q+(2*(j%2)-1)*np.sqrt(f/C); w=f-A+B*v*v
            if jac:
                dx=1-2*D*B*Q;dy=D; J=np.array([[dx,dy],[-2*B*Q+2*B*v*dx,1+2*B*v*dy]])@J
            z=np.array([v,w])
        return (Si@(z-center),Si@J@S) if jac else Si@(z-center)
    def residual(t):
        er=np.array([np.cos(t),np.sin(t)]); et=np.array([-np.sin(t),np.cos(t)])
        def tang(r):return et@(G(r*er)-r*er)
        r=brentq(tang,r0*.7,r0*1.3,xtol=5e-15)
        return er@(G(r*er)-r*er),r
    def physical(z):
        z=center+S@z; Q,P=z; A,B,C=pp[1]; old=Q-np.sqrt((P+A-B*Q*Q)/C)
        beta=np.pi-a-eps+delta; alpha=a+eps+delta
        w=(old-np.cos(2*beta)*Q)/np.sin(2*beta); pos=np.array([-P-Q*w,1-(Q*Q+w*w)/2]); vel=np.array([Q,w]); err=0
        for j in range(6):
            hits=[]
            for kk,ang in enumerate([alpha,beta]):
                e=np.array([np.cos(ang),np.sin(ang)]); n=np.array([-e[1],e[0]])*(1-2*kk)
                for tt in np.roots([-n[1]/2,n@vel,n@pos]):
                    if abs(tt.imag)>1e-10 or tt.real<1e-8: continue
                    t=tt.real; rr=pos+vel*t+np.array([0,-t*t/2]); vv=vel+np.array([0,-t])
                    if rr@e>0 and vv@n<0: hits.append((t,kk,rr,vv-2*(vv@n)*n))
            _,kk,pos,vel=min(hits,key=lambda x:x[0]); assert kk==j%2
            A,B,C=pp[j%2]; Q,P=z; f=P+A-B*Q**2; v=Q+(2*(j%2)-1)*np.sqrt(f/C); z=np.array([v,f-A+B*v*v]); err=max(err,np.linalg.norm(z-np.array([vel[0],-pos[0]-vel[0]*vel[1]]),np.inf))
        return err
    ts=np.linspace(-.012,2*np.pi-.012,721); vals=[residual(t)[0] for t in ts]; roots=[]
    for i in range(len(ts)-1):
        if vals[i]*vals[i+1]<0:
            t=brentq(lambda t:residual(t)[0],ts[i],ts[i+1],xtol=1e-11); _,r=residual(t);z=r*np.array([np.cos(t),np.sin(t)]);out,J=G(z,True); det=np.linalg.det(J-np.eye(2));roots.append((t,r/r0,det/eps**3,np.linalg.norm(out-z),physical(z)))
    print('eps ratio',eps,ratio,'roots',len(roots),'ell',sum(v[2]>0 for v in roots),'angles',np.round(np.rad2deg([v[0] for v in roots]),3),'r range',min(v[1] for v in roots),max(v[1] for v in roots),'res',max(v[3] for v in roots),'physical',max(v[4] for v in roots),flush=True)
    return roots
if __name__=='__main__':
 for eps in [.0004,.0001,.000025]:
    for ratio in [0,.5,.9,1.1,1.5]:setup(eps,ratio)
 print(np.__version__,scipy.__version__)
