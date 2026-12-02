import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np
import scipy, sys, json
from scipy.linalg import schur
from scipy.optimize import linear_sum_assignment
from scipy.special import ai_zeros
P_MAX=.30; Q_MAX=.45; RHO=.045; ORDER=20

def basis(q,modes=10,order=ORDER,rho=RHO):
    if order==0: # smooth cutoff: exactly zero for |Q| <= 0.10
        delta=np.abs(q)-.10; active=delta>0
        env=np.zeros_like(q);de=np.zeros_like(q)
        env[active]=np.exp(-(rho/delta[active])**2)
        de[active]=env[active]*2*rho*rho*np.sign(q[active])/delta[active]**3
    else:
        r=(order+2)//2
        z=q*q/(q*q+rho*rho); env=z**r
        de=2*r*rho*rho*q**(2*r-1)/(q*q+rho*rho)**(r+1)
    B=[];D=[]
    for m in range(1,modes+1):
        w=m*np.pi/Q_MAX
        for t,dt in [(np.cos(w*q),-w*np.sin(w*q)),(np.sin(w*q),w*np.cos(w*q))]:
            B.append(env*t);D.append(de*t+env*dt)
    return np.array(B).T,np.array(D).T

def wrap(x):return np.angle(np.exp(1j*x))
class Model:
    def __init__(self,N,modes=10,order=ORDER,rho=RHO):
        self.N=N; self.modes=modes;self.order=order;self.rho=rho
        j=np.arange(-(N//2),N//2+1);assert N%2
        p=2*P_MAX*j/N;q=2*Q_MAX*j/N; self.q=q
        self.hbar=2*P_MAX*Q_MAX/(np.pi*N)
        DFT=np.exp(2j*np.pi*np.outer(j,j)/N)/np.sqrt(N)
        Xint=((1+2*p)**1.5-1)/3-p
        VA=q*q/2+q**3/6
        W=np.exp(1j*Xint/self.hbar)
        UA=(DFT*np.exp(1j*VA/self.hbar))@DFT.conj().T
        F=(W[:,None]*UA[::-1,:])*W[None,:]
        self.F=DFT.conj().T@F@DFT
        self.F2=self.F@self.F
        self.B,self.D=basis(q,modes,order,rho)
        self.qfine=np.linspace(-Q_MAX,Q_MAX,8193)
        _,self.Dfine=basis(self.qfine,modes,order,rho)
    def eig(self,b,mode='one'):
        n=self.B.shape[1]
        a1=np.zeros(n) if mode=='one' else b[:n]
        a2=b if mode=='one' else b[n:]
        d1=np.exp(-1j*(self.B@a1)/self.hbar);d2=np.exp(-1j*(self.B@a2)/self.hbar)
        U=(d2[:,None]*self.F)@(d1[:,None]*self.F)
        T,Z=schur(U,output='complex');t=np.angle(np.diag(T));i=np.argsort(t)
        return t[i],Z[:,i],U
    def jac(self,Z,mode='one'):
        J2=-(abs(Z)**2).T@self.B/self.hbar
        if mode=='one':return J2
        J1=-(abs(self.F@Z)**2).T@self.B/self.hbar
        return np.column_stack([J1,J2])
    def shift(self,b,mode):
        n=self.B.shape[1];return float(max(np.max(abs(self.Dfine@b[:n])), np.max(abs(self.Dfine@b[n:])) if mode=='two' else 0))

def align(t,Z,t0,Z0):
    i,j=linear_sum_assignment(-abs(Z0.conj().T@Z)**2)
    return t0+wrap(t[j]-t0), Z[:,j],float(np.min(abs(np.sum(Z0.conj()*Z[:,j],axis=0))**2))

def fit(N,kind,n=6,mode='one',order=20,rho=RHO,shift_max=.05,modes=10):
    M=Model(N,modes,order,rho);b=np.zeros(M.B.shape[1]*(1 if mode=='one' else 2));t,Z,U=M.eig(b,mode);t0=t.copy();J=M.jac(Z,mode)
    shape=np.arange(n) if kind=='osc' else -ai_zeros(n)[0];shape=(shape-shape[0])/(shape[-1]-shape[0])
    cand=[]
    for i in range(1,N-n-1):
        idx=np.arange(i,i+n);goal=t[i]+(t[i+n-1]-t[i])*shape;D=J[idx];s=np.linalg.svd(D,compute_uv=False)
        if min(np.diff(t[i-1:i+n+1]))>1e-3:
            step=np.linalg.lstsq(D,goal-t[idx],rcond=1e-10)[0]
            cand.append((M.shift(step,mode),i,goal,s))
    _,i,goal,s0=min(cand,key=lambda c:c[0]);idx=np.arange(i,i+n)
    eps=1e-8;v=np.arange(1,len(b)+1,dtype=float);v/=np.linalg.norm(v)
    tp,Zp,_=M.eig(b+eps*v,mode);tm,Zm,_=M.eig(b-eps*v,mode)
    tp,_,_=align(tp,Zp,t,Z);tm,_,_=align(tm,Zm,t,Z)
    fd=float(np.max(abs((tp-tm)/(2*eps)-J@v)))
    trace=[];minov=1.
    for it in range(60):
        err=goal-t[idx];trace.append(float(np.max(abs(err))))
        if trace[-1]<1e-11:break
        D=M.jac(Z[:,idx],mode);step=np.linalg.lstsq(D,err,rcond=1e-10)[0]
        dim=M.B.shape[1];amp=max(np.max(abs(M.B@step[:dim])),np.max(abs(M.B@step[dim:])) if mode=='two' else 0)
        rate=min(1.,.12*M.hbar/max(1e-30,amp))
        for _ in range(30):
            bn=b+rate*step
            if M.shift(bn,mode)>shift_max:rate*=.5;continue
            tn,zn,Un=M.eig(bn,mode);tn,zn,ov=align(tn,zn,t,Z)
            if np.linalg.norm(goal-tn[idx])<np.linalg.norm(err) and ov>.6:
                b,t,Z,U=bn,tn,zn,Un;minov=min(minov,ov);break
            rate*=.5
        else:break
    s1=np.linalg.svd(M.jac(Z[:,idx],mode),compute_uv=False)
    o=dict(N=N,kind=kind,n=n,mode=mode,order=order,rho=rho,modes=modes,shift_max=shift_max,idx=idx.tolist(),initial=t0[idx].tolist(),target=goal.tolist(),final=t[idx].tolist(),trace=trace,final_error=float(np.max(abs(t[idx]-goal))),sv0=s0.tolist(),sv1=s1.tolist(),fd=fd,max_shift=M.shift(b,mode),min_overlap=minov,unitarity=float(np.linalg.norm(U.conj().T@U-np.eye(N),2)),b=b.tolist())
    print(json.dumps(o),flush=True);return o

def symmetry(N=63):
    M=Model(N);b=np.zeros(4*M.modes);t,Z,U=M.eig(b,'two');J=M.jac(Z,'two');d=M.B.shape[1]
    print(json.dumps(dict(symmetry=N,max_difference=float(np.max(abs(J[:,:d]-J[:,d:]))),min_gap=float(np.min(np.diff(t))),unitarity=float(np.linalg.norm(U.conj().T@U-np.eye(N),2)))),flush=True)

if __name__=='__main__':
    print(sys.version,np.__version__,scipy.__version__,flush=True)
    symmetry()
    for N in (63,95):
        for n in (3,6):
            for kind in ('osc','airy'):
                fit(N,kind,n)
    for kind in ('osc','airy'):
        fit(95,kind,12,modes=16)
        fit(95,kind,6,mode='two')

    for kind in ('osc','airy'):
        fit(95,kind,12,mode='two',modes=16)
        fit(95,kind,6,order=40)
        fit(95,kind,12,mode='two',modes=16,order=0)
    for N in (63,95):
        M=Model(N);t,Z,U=M.eig(np.zeros(2*M.modes));A=abs(Z)**2
        s=np.linalg.svd(A[M.q!=0,:],compute_uv=False)
        print(json.dumps(dict(rank_test=N,rank=int(np.sum(s>1e-10)),parity=float(np.max(abs(A-A[::-1,:]))),odd_jac=float(np.max(abs(M.jac(Z)[:,1::2]))),smallest_nonzero=float(s[(N-1)//2-1]),largest_zero=float(s[(N-1)//2]))),flush=True)
