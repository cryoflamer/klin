"""Physical tangent responses to independent Fourier harmonics of the kick."""
import numpy as np
from scipy.linalg import solve_banded
from finite import orbit, K, tw

H=np.arange(1,5)
def response(p,q,U):
    n=q//2-int(q%2==0); x=(np.arange(q)*p%q)/q+U
    phase=tw*x; h=H[None,:]; a=phase[:,None]*h
    ab=np.ones((3,n)); ab[1]=-2-K*np.cos(phase[1:n+1]);ab[1,-1]-=q%2
    rhs=np.sin(a[1:n+1])/(tw*h)
    u=solve_banded((1,1),ab,rhs)
    u=np.vstack([np.zeros((1,len(H))),u,*([np.zeros((1,len(H)))] if q%2==0 else []),-u[::-1]])
    assert u.shape==(q,len(H))
    f=np.roll(u,1,axis=0)-2*u+np.roll(u,-1,axis=0)-K*np.cos(phase[:,None])*u-np.sin(a)/(tw*h)
    # longdouble accumulation, double-precision orbits and tangent solves.
    J=np.eye(2,dtype=np.longdouble); D=np.zeros((len(H),2,2),dtype=np.longdouble)
    for i in range(q):
        v=np.longdouble(K*np.cos(phase[i])); dv=np.cos(a[i])-K*tw*np.sin(phase[i])*u[i]
        M=np.array([[1+v,1],[v,1]],dtype=np.longdouble)
        E=np.zeros_like(D);E[:,0,0]=E[:,1,0]=dv
        D=M@D+E@J;J=M@J
    idx=pow(p,-1,q);g=x[idx];b=J[0,1];R=(2-np.trace(J))/4
    r=-np.trace(D,axis1=1,axis2=2)/4
    area=2*u[idx]/g-D[:,0,1]/b
    return np.array([r,area],float),float(R),float(np.max(abs(f))),float(np.linalg.det(np.array(J,float))-1)

def main():
    p,q,pp,qq=1,4,0,1;old=None; rows=[];qs=[]
    for _ in range(7):
        try:old,_=orbit(p,q,old)
        except ValueError as e:print('FAIL',q,e);break
        B,r,err,det=response(*old);qs.append(q);rows.append(B)
        print('ROW',q,'R',r,'tangent residual',err,'deterr',det,'Rgrad',B[0].tolist(),'logAgrad',B[1].tolist(),flush=True)
        p,q,pp,qq=4*p+pp,4*q+qq,p,q
    rows=np.array(rows);qs=np.array(qs)
    for i in range(2,len(qs)):
        print('CYCLE',qs[i-2],qs[i],(rows[i]/rows[i-2]).tolist(),flush=True)
    # Fit cancellation ONLY at q305 using residue slope, test later periods and a distinct observable.
    k=np.where(qs==305)[0][0];c=rows[k,0,1:]/rows[k,0,0]
    print('CANCEL_COEFF',c.tolist())
    for i,q in enumerate(qs):
        S=rows[i,:,1:]-rows[i,:,0,None]*c
        print('CANCEL',int(q),S.tolist(),'relative', (S/rows[i,:,0,None]).tolist())
    for i in range(2,len(qs)):
        T=rows[i-2:i+1].reshape(-1,len(H));T=T/np.linalg.norm(T,axis=1)[:,None]
        sv=np.linalg.svd(T,compute_uv=False);print('RANK',qs[i-2],qs[i],sv.tolist(),sv[1]/sv[0])
if __name__=='__main__':main()
