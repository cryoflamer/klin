"""Compensated low-order h coefficients, preserving H4 and H8."""
from verify_universal_quantum import np, schur, ai_zeros, align, threadpool_limits, json
def phicoef(z):
    # h1,h3,h4,h5 free. h6 chosen for B=-25/6, h2=1.
    a,c,d,e=np.array([-1,-1,1,-1])+z*np.array([1.,4.,8.,16.])
    B0=2*a*a*d-4*a*c+20*a*e+2-12*d-33*c*c-30*d*d
    h=np.array([1,a,1,c,d,e,(-25-B0)/30])
    coef=np.zeros(7,dtype=h.dtype);coef[0]=1
    for i in range(1,7):coef[i]=-sum(h[j]*coef[i-j] for j in range(1,i+1))
    return np.r_[0,0,coef/(np.arange(1,8)*np.arange(2,9))]
class LowModel:
    def __init__(self,N):
        self.N=N;j=np.arange(-(N//2),N//2+1)
        self.p=.6*j/N;self.q=.9*j/N;self.hbar=.54/(2*np.pi*N)
        self.F=np.exp(2j*np.pi*np.outer(j,j)/N)/np.sqrt(N)
        self.grid=np.linspace(-.65,.65,4097)
    def eig(self,z):
        c=phicoef(z);d=np.polynomial.polynomial.polyder(c);dd=np.polynomial.polynomial.polyder(d)
        margin=np.min(np.polynomial.polynomial.polyval(self.grid,dd))
        if margin<.12:raise ValueError("monotonicity")
        f=lambda x:np.polynomial.polynomial.polyval(x,d)
        if f(-.65)>=self.p[0] or f(.65)<=self.p[-1]:raise ValueError("range")
        lo=np.full(self.N,-.65);hi=np.full(self.N,.65)
        for _ in range(48):
            x=(lo+hi)/2;mask=f(x)<self.p;lo=np.where(mask,x,lo);hi=np.where(mask,hi,x)
        x=(lo+hi)/2;phi=lambda x:np.polynomial.polynomial.polyval(x,c)
        U=np.exp(2j*(self.p*x-phi(x))/self.hbar)[:,None]*((self.F*np.exp(1j*phi(self.q)/self.hbar))@self.F.conj().T)[::-1,:]
        T,Z=schur(U,output="complex");t=np.angle(np.diag(T));i=np.argsort(t)
        return t[i],Z[:,i],U,x,margin
    def jac(self,z,Z,x):
        dc=np.column_stack([phicoef(z+1e-25j*v).imag/1e-25 for v in np.eye(4)])
        Gq=np.polynomial.polynomial.polyvander(self.q,8)@dc
        Gp=np.polynomial.polynomial.polyvander(x,8)@dc
        return ((abs(self.F.conj().T@Z)**2).T@Gq-2*(abs(Z)**2).T@Gp)/self.hbar,Gq,Gp
def fitlow(N,L,kind):
    m=LowModel(N);z=np.zeros(4);t,Z,U,x,margin=m.eig(z);D,*_=m.jac(z,Z,x)
    shape=np.arange(L,dtype=float) if kind=="osc" else -ai_zeros(L)[0];shape=(shape-shape[0])/(shape[-1]-shape[0])
    cand=[]
    for i in range(1,N-L-1):
        idx=np.arange(i,i+L);goal=t[i]+(t[i+L-1]-t[i])*shape
        if min(np.diff(t[i-1:i+L+1]))>.001:
            step=np.linalg.lstsq(D[idx],goal-t[idx],rcond=1e-10)[0]
            cand.append((np.linalg.norm(step),i,goal))
    _,i,goal=min(cand,key=lambda a:a[0]);idx=np.arange(i,i+L)
    trace=[];s0=np.linalg.svd(D[idx],compute_uv=False)
    for it in range(61):
        err=goal-t[idx];trace.append(float(max(abs(err))))
        if trace[-1]<1e-10 or it==60:break
        D,Gq,Gp=m.jac(z,Z[:,idx],x);step=np.linalg.lstsq(D,err,rcond=1e-10)[0]
        rate=min(1.,.12*m.hbar/max(1e-30,max(abs(Gq@step)),2*max(abs(Gp@step))),.05/max(1e-30,max(abs(step))))
        for _ in range(30):
            try:
                zn=z+rate*step;tn,Vn,Un,xn,mn=m.eig(zn);tn,Vn,ov=align(tn,Vn,t,Z)
                if np.linalg.norm(goal-tn[idx])<np.linalg.norm(err) and ov>.6:
                    z,t,Z,U,x,margin=zn,tn,Vn,Un,xn,mn;break
            except ValueError:pass
            rate*=.5
        else:break
    return dict(N=N,L=L,kind=kind,index=i,initial_error=trace[0],final_error=trace[-1],iterations=len(trace)-1,margin=float(margin),z=z.tolist(),sv_initial=s0.tolist(),sv_final=np.linalg.svd(m.jac(z,Z[:,idx],x)[0],compute_uv=False).tolist(),target=goal.tolist(),final=t[idx].tolist(),trace=trace)

if __name__=="__main__":
    with threadpool_limits(limits=1):
        for N in (63,95):
            for k in ("osc","airy"):
                print(json.dumps(fitlow(N,3,k)),flush=True)
