import numpy as np
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'116'))
sys.path.insert(0,'/tmp/klin116')
from tail import orbit, KS, TW

def data(m,K,p,q):
    X=orbit(p,q,0,K)
    # work with phases reduced before evaluating sine/cosine
    x=X%1
    # lift neighbor with base phase 1/q, not nearest by wrapped float
    k=pow(p,-1,q); gap=X[k]-round(k*p/q-1/q)
    J=np.eye(2,dtype=np.longdouble)
    for z in x:
        v=np.longdouble(K)*np.cos(np.longdouble(TW)*np.longdouble(z))
        J=np.array([[1+v,1],[v,1]],dtype=np.longdouble)@J
    u=X-np.arange(q)*p/q
    res=max(abs(np.roll(u,1)-2*u+np.roll(u,-1)-K/TW*np.sin(TW*x)))
    f=(np.arange(q)*p%q)/q; hull=(f+u)[np.argsort(f)];order=min(np.diff(np.r_[hull,hull[0]+1]))
    area=gap**2/abs(J[0,1]);R=float((2-np.trace(J))/4)
    return gap,float(J[0,1]),float(area),R,res,order

if __name__=='__main__':
    print(np.__version__,flush=True)
    for m,K in enumerate(KS,4):
        rho=2/(m+np.sqrt(m*m+4));M=1/rho
        for k in [0.,K]:
            p,q=1,m;pp,qq=0,1;old=None
            for j in range(2,5):
                pp,p=p,m*p+pp;qq,q=q,m*q+qq
                try:
                    a=data(m,k,p,q);ratio=old[2]/a[2] if old else np.nan;eta=np.log(ratio)/np.log(M);print(m,k,j,p,q,*a,ratio,eta,flush=True);old=a
                except Exception as e:print('FAIL',m,k,j,repr(e),flush=True);break
