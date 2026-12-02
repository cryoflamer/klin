import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import numpy as np
import scipy
from scipy.linalg import schur
from scipy.optimize import linear_sum_assignment
from scipy.special import ai_zeros

class Map:
    def __init__(self,N,k=1.,modes=6):
        self.N=N; self.k=k; self.hbar=2/N
        j=np.arange(-(N//2),N//2+1); assert N%2
        self.p=2*j/N; q=2*np.pi*j/N
        F=np.exp(2j*np.pi*np.outer(j,j)/N)/np.sqrt(N)
        self.base=(F*np.exp(1j*k*(1-np.cos(q))/self.hbar))@F.conj().T
        self.base=self.base[::-1,:] # parity after A
        p=self.p
        self.V=2*(p*np.arcsin(p)+np.sqrt(1-p*p)-1)
        # g(0)=0, g'(0)=0, no global phase parameter or shift of the central collision.
        self.g=np.column_stack([f(m*np.pi*p) - (1 if f==np.cos else m*np.sin(np.pi*p)) for m in range(1,modes+1) for f in (np.cos,np.sin) if not(f==np.sin and m==1)])
        self.dg=np.column_stack([(-m*np.pi*np.sin(m*np.pi*p) if f==np.cos else m*np.pi*(np.cos(m*np.pi*p)-np.cos(np.pi*p))) for m in range(1,modes+1) for f in (np.cos,np.sin) if not(f==np.sin and m==1)])
    def eig(self,b):
        U=np.exp(1j*(self.V+self.g@b)/self.hbar)[:,None]*self.base
        T,Z=schur(U,output='complex'); phases=np.angle(np.diag(T)); i=np.argsort(phases)
        return phases[i],Z[:,i],U
    def derivative(self,Z): return (abs(Z)**2).T@self.g/self.hbar

def wrap(x): return np.angle(np.exp(1j*x))
def align(t,Z,ref_t,ref_Z):
    i,j=linear_sum_assignment(-abs(ref_Z.conj().T@Z)**2); assert np.array_equal(i,np.arange(len(t)))
    return ref_t+wrap(t[j]-ref_t),Z[:,j],np.min(np.abs(np.sum(ref_Z.conj()*Z[:,j],axis=0))**2)

def fit(N,kind,L=6,fixed=False,modes=6):
    M=Map(N,modes=modes); b=np.zeros(M.g.shape[1]); t0,Z0,U0=M.eig(b)
    # Deterministic selection, depending on target. In fixed mode endpoints are prescribed.
    x=np.arange(L)+.5; airy=-ai_zeros(L)[0]
    shape=[x,airy][kind=='airy']; shape=(shape-shape[0])/(shape[-1]-shape[0])
    candidates=[]
    for j in range(2,N-L-2):
        idx=np.arange(j,j+L); t=t0[idx]; D=M.derivative(Z0[:,idx]); s=np.linalg.svd(D,compute_uv=False)
        target=(-1.6+.4*shape) if fixed else t[0]+(t[-1]-t[0])*shape
        gap=min(np.diff(t0[j-1:j+L+1]));
        # avoid near degeneracy; prefer well conditioned and small required coefficients
        if gap>0.006:
            candidates.append(((np.linalg.norm(target-t) if fixed else np.linalg.norm(np.linalg.pinv(D)@(target-t))),j,s[-1]))
    _,j,_=min(candidates); idx=np.arange(j,j+L); target=(-1.6+.4*shape) if fixed else t0[j]+(t0[j+L-1]-t0[j])*shape
    t,Z=t0.copy(),Z0.copy(); trace=[]; min_overlap=1.
    D=M.derivative(Z[:,idx]); s0=np.linalg.svd(D,compute_uv=False)
    # centered directional finite difference check, tracked using overlaps
    v=np.arange(1,len(b)+1,dtype=float); v/=np.linalg.norm(v); eps=1e-7
    tp,zp,_=M.eig(b+eps*v); tm,zm,_=M.eig(b-eps*v)
    tp,_,_=align(tp,zp,t,Z); tm,_,_=align(tm,zm,t,Z)
    fd=np.max(abs((tp[idx]-tm[idx])/(2*eps)-D@v))
    for it in range(100):
        err=target-t[idx]; trace.append(float(np.max(abs(err))))
        if trace[-1]<1e-11: break
        D=M.derivative(Z[:,idx]); step=np.linalg.lstsq(D,err,rcond=1e-10)[0]
        # enforce small step in operator norm to track branches
        rate=min(1.,.15*M.hbar/max(1e-30,np.max(abs(M.g@step))))
        for _ in range(30):
            bn=b+rate*step; tn,zn,_=M.eig(bn); tn,zn,ov=align(tn,zn,t,Z)
            if np.linalg.norm(target-tn[idx])<np.linalg.norm(err) and ov>.6:
                b,t,Z=bn,tn,zn; min_overlap=min(min_overlap,ov); break
            rate*=.5
        else: break
    tf,Zf,U=M.eig(b); s1=np.linalg.svd(M.derivative(Z[:,idx]),compute_uv=False)
    # periodic phase distance to all untracked eigenvalues
    gap=np.min(abs(wrap(t[idx,None]-t[np.setdiff1d(np.arange(N),idx)][None,:])))
    return dict(N=N,kind=kind,L=L,fixed=fixed,modes=modes,indices=idx.tolist(),initial=t0[idx].tolist(),target=target.tolist(),final=t[idx].tolist(),initial_error=trace[0],final_error=trace[-1],iterations=len(trace)-1,sv_initial=s0.tolist(),sv_final=s1.tolist(),fd_error=float(fd),unitarity=float(np.linalg.norm(U.conj().T@U-np.eye(N),ord=2)),min_overlap=float(min_overlap),other_gap=float(gap),max_shift_R=float(np.max(abs(M.dg@b))),b=b.tolist(),trace=trace)

if __name__=='__main__':
    import json,sys
    print('versions',np.__version__,scipy.__version__,sys.version,flush=True)
    for N in (63,95,127):
        for kind in ('osc','airy'):
            print(json.dumps(fit(N,kind)),flush=True)
    for kind in ('osc','airy'):
        print(json.dumps(fit(95,kind,fixed=True,modes=10)),flush=True)
        print(json.dumps(fit(127,kind,L=12,modes=14)),flush=True)
    # No re-fit: move the N=95 fixed-target coefficients to a different effective hbar.
    for kind in ('osc','airy'):
        r=fit(95,kind,fixed=True,modes=10)
        for N in (63,127):
            M=Map(N,modes=10); t,_,_=M.eig(np.array(r['b']))
            target=np.array(r['target'])
            cost=abs(wrap(target[:,None]-t[None,:])); i,j=linear_sum_assignment(cost)
            print(json.dumps(dict(transfer_from=95,N=N,kind=kind,nearest_distinct_max_error=float(np.max(cost[i,j])))),flush=True)
