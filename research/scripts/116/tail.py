import numpy as np
import scipy
from scipy.linalg import solve_banded, eigvalsh_tridiagonal
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from collections import Counter
import sys
TW=2*np.pi
KS=[.804725446277794,.721016128065553,.647356321036747,.584791177298598,.532152919285599,.487794620108218,.450173079046931]

def orbit(p,q,j,K):
    h=q//2
    if j==0 or q%2:
        ph=j/2; i=np.arange(1,h+1 if q%2 else h); l=0; r=-1 if q%2 else 0
    else:
        ph=p/(2*q);i=np.arange(h);l=r=-1
    x=(i*p%q)/q+ph;u=np.zeros(len(x));ab=np.ones((3,len(x)))
    def grad(u,k):return np.r_[l*u[0],u[:-1]]-2*u+np.r_[u[1:],r*u[-1]]-k/TW*np.sin(TW*(x+u))
    for k in np.linspace(0,K,201):
        for it in range(50):
            g=grad(u,k);err=max(abs(g))
            if err<2e-14:break
            ab[1]=-2-k*np.cos(TW*(x+u));ab[1,0]+=l;ab[1,-1]+=r;du=solve_banded((1,1),ab,-g)
            for a in 2.**-np.arange(25):
                v=u+a*du
                if max(abs(grad(v,k)))<err:break
            else:raise ValueError('orbit damping')
            u=v
        else:raise ValueError('orbit iterations')
    if q%2:U=np.r_[0.,u,-u[::-1]]
    elif j==0:U=np.r_[0.,u,0.,-u[::-1]]
    else:U=np.r_[u,-u[::-1]]
    return np.arange(q)*p/q+ph+U

def directJ(x,K):
    M=np.eye(2,dtype=np.longdouble)
    for z in x:
        v=np.longdouble(K)*np.cos(np.longdouble(TW)*np.longdouble(z%1));M=np.array([[1+v,1],[v,1]],dtype=np.longdouble)@M
    return M

def action(x,K):return np.sum(np.diff(x)**2/2+K/TW**2*(1-np.cos(TW*x[:-1])),dtype=np.longdouble)

def segment(a,b,N,K):
    # Only endpoints supplied, not internal orbit data.
    h=np.arccosh(1+K/2);j=np.arange(N+1);s=np.floor(a)+1; x=s+((a-s)*np.sinh(h*(N-j))+(b-s)*np.sinh(h*j))/np.sinh(h*N);n=N-1
    if n:
        ab=np.zeros((3,n));ab[0,1:]=ab[2,:-1]=-1
        def grad(x):return 2*x[1:-1]-x[:-2]-x[2:]+K/TW*np.sin(TW*x[1:-1])
        for it in range(60):
            g=grad(x);err=max(abs(g))
            if err<2e-14:break
            ab[1]=2+K*np.cos(TW*x[1:-1]);du=solve_banded((1,1),ab,-g)
            for f in 2.**-np.arange(25):
                w=x.copy();w[1:-1]+=f*du
                if max(abs(grad(w)))<err:break
            else:raise ValueError(('segment damping',a,b,N,err))
            x=w
        else:raise ValueError(('segment iterations',a,b,N))
        ab[1]=2+K*np.cos(TW*x[1:-1]);v=np.zeros((n,2));v[0,0]=v[-1,1]=1;Hinv=solve_banded((1,1),ab,v)
        A=1+K*np.cos(TW*a)-Hinv[0,0];B=1-Hinv[-1,1];C=-Hinv[0,1]
        mineig=eigvalsh_tridiagonal(ab[1],-np.ones(n-1),select='i',select_range=(0,0))[0]
    else:A=1+K*np.cos(TW*a);B=1.;C=-1.;mineig=np.inf;err=0.
    g1=a-x[1]+K/TW*np.sin(TW*a);g2=b-x[-2]
    J=np.array([[-A/C,-1/C],[C-B*A/C,-B/C]],dtype=np.longdouble)
    return action(x,K),g1,g2,A,B,C,J,x,mineig,err

def partition(X,p,s):
    q=len(X);prev=np.r_[X[-1]-p,X[:-1]];dif=np.floor(X-s)-np.floor(prev-s)
    if min(X-prev)<=0 or not np.all((dif==0)|(dif==1)):raise ValueError('not monotonic or skipped section')
    ids=np.where(dif==1)[0];assert len(ids)==p
    N=np.diff(np.r_[ids,ids[0]+q]);return ids,N

def reduced(U,N,K,p):
    b=len(U);W=[];g=np.zeros(b);diag=np.zeros(b);cross=np.zeros(b);M=np.eye(2,dtype=np.longdouble);parts=[]
    for i in range(b):
        j=(i+1)%b;a=U[i];bb=U[j]+(p if j==0 else 0);shift=np.floor(a);r=segment(a-shift,bb-shift,int(N[i]),K);W.append(r[0]);g[i]+=r[1];g[j]+=r[2];diag[i]+=r[3];diag[j]+=r[4];cross[i]=r[5];M=r[6]@M;parts.append((r,shift))
    return np.sum(W,dtype=np.longdouble),g,diag,cross,M,parts

def check(m,p,q,j,s):
    K=KS[m-4];X=orbit(p,q,j,K);ids,N=partition(X,p,s);U=X[ids];b=len(U);ix=np.arange(b)
    W,g,d,c,M,parts=reduced(U,N,K,p)
    ext=np.r_[X,X+p];xs=ext[ids[0]:ids[0]+q+1];recon=np.concatenate([r[7][:-1]+shift for r,shift in parts]);err=max(abs(recon-xs[:-1]));R=lambda M:float((2-np.trace(M))/4);MJ=directJ(xs[:-1],K)
    je=max(np.max(abs(r[6]-directJ(r[7][:-1],K))) for r,_ in parts);det=max(abs(r[6][0,0]*r[6][1,1]-r[6][0,1]*r[6][1,0]-1) for r,_ in parts)
    # Independent reduced Newton from perturbed cut values, on fixed return word.
    v=U+0.00005*np.sin(TW*(np.arange(b)+.37)/b);best=None
    for it in range(25):
        w,f,d,c,mat,pts=reduced(v,N,K,p);fn=max(abs(f))
        if fn<5e-14:best=(v.copy(),mat,pts,fn,it);break
        H=coo_matrix((np.r_[d,c,c],(np.r_[ix,ix,(ix+1)%b],np.r_[ix,(ix+1)%b,ix])),shape=(b,b)).tocsc();step=spsolve(H,-f)
        for a in 2.**-np.arange(20):
            vv=v+a*step
            if max(abs(reduced(vv,N,K,p)[1]))<fn:break
        else:raise ValueError('reduced damping')
        v=vv
    if best is None:raise ValueError('reduced Newton')
    v,mat,pts,fn,it=best;vv=np.concatenate([r[7][:-1]+shift for r,shift in pts]);ids2,N2=partition(vv,p,s)
    word_ok=np.array_equal(N,N2) and ids2[0]==0
    print('ROW',m,p,q,j,s,'word',dict(sorted(Counter(N).items())),'err',float(err),'act',float(abs(W-action(xs,K))),'grad',max(abs(g)),'J',float(je),'det',float(det),'R',R(MJ),R(M),'Rerr',abs(R(M)-R(MJ)),'eig',min(r[8] for r,_ in parts),'twist',min(-r[5] for r,_ in parts),'reduced_err',max(abs(vv-xs[:-1])),'reduced_Rerr',abs(R(mat)-R(MJ)),'reduced_res',fn,'iter',it,'word_ok',word_ok,flush=True)
if __name__=='__main__':
 print(sys.version,np.__version__,scipy.__version__,flush=True)
 for m in map(int,sys.argv[1:] or range(4,11)):
    for p,q in [(m,m*m+1),(m*m+1,m**3+2*m)]:
        for j in range(2):
            for s in [.47,.53]:
                try:check(m,p,q,j,s)
                except Exception as e:print('FAIL',m,p,q,j,s,repr(e),flush=True)
