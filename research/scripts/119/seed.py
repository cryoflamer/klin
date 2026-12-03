import numpy as np, sys
from scipy.linalg import solve_banded
KS=[.804725446277794,.721016128065553,.647356321036747,.584791177298598,.532152919285599,.487794620108218,.450173079046931]
def seed(m,p,q,j):
    h=q//2
    if j==0 or q%2: ph=j/2; i=np.arange(1,h+1 if q%2 else h); l=0;r=-1 if q%2 else 0
    else: ph=p/(2*q);i=np.arange(h);l=r=-1
    x=(i*p%q)/q+ph;u=np.zeros(len(x));ab=np.ones((3,len(x)));tw=2*np.pi
    def grad(u,k):return np.r_[l*u[0],u[:-1]]-2*u+np.r_[u[1:],r*u[-1]]-k/tw*np.sin(tw*(x+u))
    K=KS[m-4];k=0.;step=.005
    while k<K:
        kk=min(K,k+step);v=u.copy();ok=False
        for _ in range(80):
            g=grad(v,kk);err=max(abs(g))
            if err<2e-13:ok=True;break
            ab[1]=-2-kk*np.cos(tw*(x+v));ab[1,0]+=l;ab[1,-1]+=r;du=solve_banded((1,1),ab,-g)
            for a in 2.**-np.arange(25):
                w=v+a*du
                if max(abs(grad(w,kk)))<err:break
            else:break
            v=w
        if ok:u=v;k=kk;step=min(.005,step*1.5)
        else:
            step/=2
            if step<1e-9: raise ValueError((m,p,q,j,k,err))
    np.savetxt(f'seed{m}_{q}_{j}.txt',u,fmt='%.17g');print(m,p,q,j,k,err,flush=True)
if __name__=='__main__':
 m,p,q=map(int,sys.argv[1:4]);
 for j in range(2):seed(m,p,q,j)
