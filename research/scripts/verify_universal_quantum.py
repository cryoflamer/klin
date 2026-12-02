"""Inverse phase control of the Legendre-linked universal map."""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import numpy as np
import scipy
from scipy.linalg import schur
from scipy.optimize import linear_sum_assignment
from scipy.special import ai_zeros
from threadpoolctl import threadpool_limits
import sys,json

class Model:
    def __init__(self,N,order,M=8):
        self.N=N; self.r=order//2+1; self.M=M
        j=np.arange(-(N//2),N//2+1)
        self.p=.6*j/N; self.q=.9*j/N
        self.hbar=.54/(2*np.pi*N)
        self.F=np.exp(2j*np.pi*np.outer(j,j)/N)/np.sqrt(N)
        self.grid=np.linspace(-.65,.65,4097)
        self.Gq=self.basis(self.q)[0]; self.Gdd=self.basis(self.grid)[2]
    def basis(self,x):
        s=.045; r=self.r; d=x*x+s*s; y=x*x/d
        yp=2*x*s*s/d**2; ypp=2*s*s*(s*s-3*x*x)/d**3
        E=y**r; Ep=r*y**(r-1)*yp
        Epp=r*(r-1)*y**(r-2)*yp**2+r*y**(r-1)*ypp
        w=np.arange(1,self.M+1)*np.pi/.45
        t=x[:,None]*w
        c=np.column_stack([np.cos(t),np.sin(t)])
        cp=np.column_stack([-np.sin(t)*w,np.cos(t)*w]); cpp=-c*np.tile(w*w,2)
        return E[:,None]*c,Ep[:,None]*c+E[:,None]*cp,Epp[:,None]*c+2*Ep[:,None]*cp+E[:,None]*cpp
    def eig(self,b):
        margin=np.min(1+self.grid+self.Gdd@b)
        if margin<.12: raise ValueError("monotonicity")
        def f(x):return x+x*x/2+self.basis(x)[1]@b
        if f(np.array([-.65]))[0]>=self.p[0] or f(np.array([.65]))[0]<=self.p[-1]:raise ValueError("inverse range")
        lo=np.full(self.N,-.65);hi=np.full(self.N,.65)
        for _ in range(48):
            x=(lo+hi)/2;mask=f(x)<self.p;lo=np.where(mask,x,lo);hi=np.where(mask,hi,x)
        x=(lo+hi)/2
        phi=lambda x:x*x/2+x**3/6+self.basis(x)[0]@b
        V=2*(self.p*x-phi(x));A=phi(self.q)
        U=np.exp(1j*V/self.hbar)[:,None]*((self.F*np.exp(1j*A/self.hbar))@self.F.conj().T)[::-1,:]
        T,Z=schur(U,output="complex");t=np.angle(np.diag(T));i=np.argsort(t)
        return t[i],Z[:,i],U,x,margin
    def jac(self,Z,x):
        return ((abs(self.F.conj().T@Z)**2).T@self.Gq-2*(abs(Z)**2).T@self.basis(x)[0])/self.hbar

def align(t,Z,t0,Z0):
    i,j=linear_sum_assignment(-abs(Z0.conj().T@Z)**2)
    assert np.array_equal(i,np.arange(len(t)))
    return t0+np.angle(np.exp(1j*(t[j]-t0))),Z[:,j],np.min(abs(np.sum(Z0.conj()*Z[:,j],axis=0))**2)

def fit(N,order,L,kind,M=8):
    m=Model(N,order,M);b=np.zeros(2*M);t,Z,U,x,margin=m.eig(b);t0=t.copy();D=m.jac(Z,x)
    v=np.arange(1,2*M+1,dtype=float);v/=np.linalg.norm(v);eps=1e-8
    tp,zp,*_=m.eig(b+eps*v);tm,zm,*_=m.eig(b-eps*v)
    tp,_,_=align(tp,zp,t,Z);tm,_,_=align(tm,zm,t,Z)
    fd=max(abs((tp-tm)/(2*eps)-D@v))
    shape=np.arange(L,dtype=float) if kind=="osc" else -ai_zeros(L)[0];shape=(shape-shape[0])/(shape[-1]-shape[0])
    cand=[]
    for i in range(1,N-L-1):
        idx=np.arange(i,i+L);goal=t[i]+(t[i+L-1]-t[i])*shape
        if min(np.diff(t[i-1:i+L+1]))>.001:
            step=np.linalg.lstsq(D[idx],goal-t[idx],rcond=1e-10)[0]
            cand.append((max(abs(m.Gdd@step)),i,goal))
    _,i,goal=min(cand,key=lambda a:a[0]);idx=np.arange(i,i+L)
    trace=[];minov=1.;s0=np.linalg.svd(D[idx],compute_uv=False)
    for it in range(61):
        err=goal-t[idx];trace.append(float(max(abs(err))))
        if trace[-1]<1e-10 or it==60:break
        D=m.jac(Z[:,idx],x);step=np.linalg.lstsq(D,err,rcond=1e-10)[0]
        rate=min(1.,.12*m.hbar/max(1e-30,max(abs(m.Gq@step)),2*max(abs(m.basis(x)[0]@step))))
        for _ in range(30):
            try:
                bn=b+rate*step;tn,zn,un,xn,mn=m.eig(bn);tn,zn,ov=align(tn,zn,t,Z)
                if np.linalg.norm(goal-tn[idx])<np.linalg.norm(err) and ov>.6:
                    b,t,Z,U,x,margin=bn,tn,zn,un,xn,mn;minov=min(minov,ov);break
            except ValueError:pass
            rate*=.5
        else:break
    ss=np.linalg.svd(m.jac(Z[:,idx],x),compute_uv=False)
    out=dict(N=N,order=order,L=L,kind=kind,M=M,index=i,initial_error=trace[0],final_error=trace[-1],iterations=len(trace)-1,margin=float(margin),sv_initial=s0.tolist(),sv_final=ss.tolist(),fd=float(fd),unitarity=float(np.linalg.norm(U.conj().T@U-np.eye(N),2)),min_overlap=float(minov),b=b.tolist(),target=goal.tolist(),final=t[idx].tolist(),trace=trace)
    return out
if __name__=="__main__":
    print(sys.version,np.__version__,scipy.__version__,flush=True)
    with threadpool_limits(limits=1):
        for N,order,L in [(63,20,3),(63,20,6),(95,20,6),(95,40,6),(95,20,12)]:
            for kind in ("osc","airy"):
                print(json.dumps(fit(N,order,L,kind,8 if L<12 else 12)),flush=True)
