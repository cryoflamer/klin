"""Constrained least squares for the independent-basis eigenstate residual."""
import numpy as np
from scipy.linalg import eig, null_space
from scipy.optimize import linear_sum_assignment
from quartic import grid,model,calc,fit,validate,M,B

N=128; K=256; w=1.

def operators(dim):
    W,F,q,r,D=grid(dim)
    A=np.array([(W*f)@W.T for f in F.T])
    return A, r.conj()[None,:,None]*A*r[None,None,:]

AL,AR=operators(N); BL,BR=operators(K)

def residual(c,V,ev):
    ref=np.pad(V,((0,K-N),(0,0)))
    return model(K,w,c)@ref-ref*ev

def deriv(c,V,ev,J):
    U=model(N,w,c); U2=model(K,w,c)
    ee,YY=eig(U); YY/=np.linalg.norm(YY,axis=0)
    _,ids=linear_sum_assignment(-abs(V.conj().T@YY)**2)
    Z=null_space(J,rcond=1e-12)
    ref=np.pad(V,((0,K-N),(0,0)))
    uref=U2@ref
    cols=[]
    for z in Z.T:
        A=np.einsum('m,mij->ij',z[:M],AL); C=np.einsum('m,mij->ij',z[M:],AR)
        dU=1j*(A@V*ev+U@(C@V))
        proj=YY.conj().T@dU
        den=ev[None,:]-ee[:,None]
        den[ids,np.arange(M)]=1
        proj[ids,np.arange(M)]=0
        dV=YY@(proj/den)
        dref=np.pad(dV,((0,K-N),(0,0)))
        A2=np.einsum('m,mij->ij',z[:M],BL); C2=np.einsum('m,mij->ij',z[M:],BR)
        dr=1j*(A2@uref+U2@(C2@ref))+U2@dref-dref*ev
        cols.append(dr.ravel())
    H=np.array(cols).T
    return Z,np.vstack((H.real,H.imag))

def norms(res):return np.linalg.norm(res),max(np.linalg.norm(res,axis=0))

if __name__=='__main__':
    a=np.load('w1.0.npz'); c,V,ev,J=(a[k] for k in ('c','V','ev','J'))
    print('before',norms(residual(c,V,ev)), 'N384',validate(384,w,c,V,ev), 'N512',validate(512,w,c,V,ev),flush=True)
    for it in range(6):
        res=residual(c,V,ev); err=np.linalg.norm(res)
        Z,H=deriv(c,V,ev,J)
        target=-np.r_[res.real.ravel(),res.imag.ravel()]
        step=Z@np.linalg.lstsq(H,target,rcond=1e-8)[0]
        if np.linalg.norm(step)>2e-4:step*=2e-4/np.linalg.norm(step)
        for ls in range(8):
            cc,V1,ev1,J1,_,_=fit(N,w,c+step*2.**-ls,V)
            err1=np.linalg.norm(residual(cc,V1,ev1))
            if err1<err:break
        else:
            print('no improvement',it,flush=True);break
        c,V,ev,J=cc,V1,ev1,J1
        print('it',it,'step',np.linalg.norm(step)*2.**-ls,'res',norms(residual(c,V,ev)),'coeff',np.linalg.norm(c),'phase fit',max(abs(calc(N,w,c,V)[0])),flush=True)
        if err1>=err*(1-1e-7):break
    print('after','N384',validate(384,w,c,V,ev),'N512',validate(512,w,c,V,ev),flush=True)
    np.savez('optimized.npz',c=c,V=V,ev=ev,J=J)
