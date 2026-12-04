import numpy as np
from scipy.linalg import solve_banded
from scipy.optimize import root
from numba import njit
K=.804725446277794; tw=2*np.pi

def orbit(p,q,old=None):
    n=q//2-(q%2==0); x=(np.arange(1,n+1)*p%q)/q; u=np.zeros(n)
    if old:
        pp,qq,U=old; h=np.empty(qq); h[np.arange(qq)*pp%qq]=U
        u=np.interp(x,np.arange(qq+1)/qq,np.r_[h,h[0]])
    def grad(u,k):
        return np.r_[0,u[:-1]]-2*u+np.r_[u[1:],-u[-1] if q%2 else 0]-k/tw*np.sin(tw*(x+u))
    for k in ([K] if old else np.linspace(0,K,201)):
        for i in range(80):
            f=grad(u,k); err=max(abs(f))
            if err<3e-15:break
            ab=np.ones((3,n));ab[1]=-2-k*np.cos(tw*(x+u));ab[1,-1]-=q%2
            du=solve_banded((1,1),ab,-f)
            for a in 2.**-np.arange(30):
                if max(abs(grad(u+a*du,k)))<err:u+=a*du;break
            else:raise ValueError('damping')
        else:raise ValueError('iteration')
    U=np.r_[0,u,[] if q%2 else [0],-u[::-1]];assert len(U)==q
    x=np.arange(q)*p%q/q+U;h=np.empty(q);h[np.arange(q)*p%q]=x
    J=np.eye(2)
    for z in x:
        v=K*np.cos(tw*z);J=np.array([[1+v,1],[v,1]])@J
    g=h[1]; b=J[0,1]; return (p,q,U),np.array([g,g/abs(b),p/q+U[1]])

@njit
def evolve(x,v,N):
    w=0;J=np.eye(2)
    for i in range(N):
        k=K/2*np.cos(tw*x);v+=K/(2*tw)*np.sin(tw*x);x+=v
        j=np.floor(x);w+=int(j);x-=j
        h=K/2*np.cos(tw*x);v+=K/(2*tw)*np.sin(tw*x)
        J=np.array([[1+k,1.],[h*(1+k)+k,1+h]])@J
    return x,w,v,J

def test(a,b,previous):
    p,q=a[0][:2]; pp,qq=previous[0][:2];g,t,y=a[1]; G,T,Y=b[1];N=10*q+2*qq; k=10*p+2*pp
    assert b[0][1]==17*q+4*qq and b[0][0]==17*p+4*pp
    def f(z,jac=False):
        x,w,v,J=evolve(g*z[0],y+t*z[1],N)
        if jac:return (J@np.diag([g,t])-np.diag([G,T]))/np.array([g,t])[:,None]
        return np.array([(x+(w-k)-G*z[0])/g,(v-Y-T*z[1])/t])
    roots=[]
    for x in [-.8,-.6,-.31,0,.367,.6,.8]:
      for p0 in [-.8,-.4,0,.302,.4,.8,.872]:
        sol=root(f,[x,p0],jac=lambda z:f(z,True),tol=1e-9)
        z=sol.x; err=np.linalg.norm(f(z),np.inf)
        if err<1e-6 and max(abs(z))<1 and all(np.linalg.norm(z-i)>1e-4 for i in roots):roots.append(z);print('ROOT',q,N,z,err,flush=True)
      # retain all successful distinct roots
    for z in roots:
        _,_,_,J=evolve(g*z[0],y+t*z[1],N); L=np.diag([1/g,1/t])@np.linalg.solve(J,np.diag([G,T]));eig=np.linalg.eigvals(L);print('RESULT',q,b[0][1],G/g,T/t,1/(T/t),eig,1/eig,'DET',np.linalg.det(L),G*T/(g*t),'P',z,flush=True)
    if not roots:print('NO ROOT',q,flush=True)

if __name__=='__main__':
    np.set_printoptions(precision=16);a=[];p,q,pp,qq=1,4,0,1;old=None
    for i in range(6):
        old,chart=orbit(p,q,old);a.append((old,chart));print('CHART',p,q,chart,flush=True);p,q,pp,qq=4*p+pp,4*q+qq,p,q
    for i in range(1,4):test(a[i],a[i+2],a[i-1])
