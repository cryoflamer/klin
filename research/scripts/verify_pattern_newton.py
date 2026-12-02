"""Finite Hermite Newton diagnostics, hbar=1. No infinite-spectrum claim."""
import numpy as np
import scipy
from scipy.linalg import eigh, eig
from scipy.special import gammaln, roots_laguerre, roots_hermite, eval_laguerre
from scipy.optimize import linear_sum_assignment
from math import comb, factorial, log, exp


def matrices(N, M):
    F = np.zeros((M, N, N))
    fact = [factorial(j) for j in range(N+M)]
    logs = gammaln(np.arange(N)+1.)
    for m in range(min(N,M)):
        F[m,m,m] = 1
    for s in range(1,(N-1)//2+1):
        for n in range(N-2*s):
            terms = []
            for j in range(M):
                a = j-s
                coeff = comb(n-a-1,n) if a<0 else ((-1)**n*comb(a,n) if n<=a else 0)
                terms.append((-1)**j*(fact[s+j]//fact[j])*coeff)
            for m in range(M):
                integer = sum(comb(m,j)*terms[j] for j in range(m+1))
                z = 0. if not integer else (-1)**s*(1 if integer>0 else -1)*exp((logs[n]-logs[n+2*s])/2+log(abs(integer)))
                F[m,n,n+2*s] = F[m,n+2*s,n] = z
    return F


def calc(F,c,theta,labels,ref=None,jac=False,Q=None):
    M,N,_ = F.shape
    V = np.einsum('m,mij->ij',c,F)
    if Q is not None:
        V = V+Q
    vs,W = eigh(V)
    D = np.exp(-1j*theta*(np.arange(N)+.5))
    U = (W*np.exp(1j*vs))@W.T*D
    ev,vec = eig(U)
    if ref is None:
        ref = np.eye(N)[:,labels]
    overlap = abs(ref.conj().T@vec)**2
    row,col = linear_sum_assignment(-overlap)
    vec,ev = vec[:,col],ev[col]
    phases = np.angle(ev/D[labels])
    if not jac:
        return phases,vec,ev,overlap[row,col]
    diff = vs[:,None]-vs[None,:]
    K = np.exp(.5j*diff)*np.sinc(diff/(2*np.pi))
    X = W.T@vec
    J = np.array([np.einsum('ik,ij,jk->k',X.conj(),K*(W.T@f@W),X).real for f in F]).T
    return phases,vec,ev,overlap[row,col],J


def fit(F,b,theta,Q=None):
    M,N,_ = F.shape
    labels = np.arange(M)
    target = -b*labels*(labels+1.)
    c = np.zeros(M)
    ref = None
    for it in range(16):
        ph,vec,ev,ov,J = calc(F,c,theta,labels,ref,True,Q)
        res = target-ph
        err = max(abs(res))
        print('iteration',it,'error',err,'condition',np.linalg.cond(J),'overlap',ov.min(),flush=True)
        if err<1e-12:
            return c,vec,ev
        dc = np.linalg.solve(J,res)
        for ls in range(12):
            cc = c+dc*2.**-ls
            pp,vv,ee,oo = calc(F,cc,theta,labels,vec,Q=Q)
            if max(abs(target-pp))<err:
                c,ref = cc,vv
                break
        else:
            raise RuntimeError('line search failed')
    raise RuntimeError('iteration limit')


def run(F,M,N,b,theta,Q=None):
    print('fit',M,N,'quartic',Q is not None,flush=True)
    c,vec,ev = fit(F[:M,:N,:N],b,theta,None if Q is None else Q[:N,:N])
    print('coefficients',c,'norm',np.linalg.norm(c),flush=True)
    for N2 in (N,192,384):
        ff = F[:M,:N2,:N2]
        qq = None if Q is None else Q[:N2,:N2]
        labels = np.arange(M)
        ref = np.pad(vec,((0,N2-N),(0,0)))
        pp,vv,ee,ov = calc(ff,c,theta,labels,ref,Q=qq)
        err = abs(pp+b*labels*(labels+1))
        print('validation',N2,'max phase error',max(err),'min overlap',ov.min(),flush=True)
        labels = np.arange(M,M+6)
        pp2,_,_,_ = calc(ff,c,theta,labels,Q=qq)
        print('holdout',N2,'max error',max(abs(pp2+b*labels*(labels+1))),flush=True)
        V = np.einsum('m,mij->ij',c,ff)
        if qq is not None:
            V = V+qq
        vs,W = eigh(V)
        D = np.exp(-1j*theta*(np.arange(N2)+.5))
        out = W@(np.exp(1j*vs)[:,None]*(W.T@(D[:,None]*ref)))
        print('fixed state residual',N2,max(np.linalg.norm(out-ref*ev,axis=0)),flush=True)
        if M==16 and N==128 and Q is None and N2==384:
            n = np.argmax(err)
            print('worst n',n,'components',[(int(i),float(abs(vv[i,n])**2)) for i in np.argsort(abs(vv[:,n]))[-5:][::-1]],flush=True)
            target = D[n]*np.exp(-1j*b*n*(n+1))
            print('near phases',[(int(i),float(abs(D[i]-target)),float(V[i,n])) for i in np.argsort(abs(D-target))[:4]],flush=True)
    return c


if __name__=='__main__':
    F = matrices(384,16)
    # Independent two-quadrature check of the first 20 rows and columns.
    Nq = 160
    u,w = roots_laguerre(Nq)
    x,wx = roots_hermite(Nq)
    fun = 2*np.cos(2*x[:,None]*np.sqrt(u)[None,:])@(w[:,None]*np.stack([eval_laguerre(m,2*u) for m in range(16)],axis=1))
    G = np.empty((Nq,20))
    G[:,0] = np.pi**(-.25)
    G[:,1] = np.sqrt(2)*x*G[:,0]
    for n in range(1,19):
        G[:,n+1] = np.sqrt(2/(n+1))*x*G[:,n]-np.sqrt(n/(n+1))*G[:,n-1]
    ref = np.einsum('i,im,in,ik->mnk',wx,fun,G,G)
    err = np.max(abs(F[:,:20,:20]-ref))
    print('matrix quadrature max error',err,flush=True)
    assert err<1e-10
    b,theta = 1e-4,np.arccos(.6)
    for M in (6,10,16):
        run(F,M,128,b,theta)
    run(F,16,192,b,theta)
    # Exact compression of p^4, using four additional ladder levels.
    N=384
    p=np.diag(np.sqrt(np.arange(1,N+4)/2),1)
    p=p+p.T
    Q=(-2*b/3*(p@p@p@p)+b/2*np.eye(N+4))[:N,:N]
    for M in (6,10,16):
        run(F,M,128,b,theta,Q)
    print('versions',np.__version__,scipy.__version__)
