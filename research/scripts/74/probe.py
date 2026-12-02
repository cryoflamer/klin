import numpy as np
from scipy.optimize import brentq
from scipy.linalg import eigh, eigh_tridiagonal
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply
from scipy.fft import fft,ifft,fftfreq
import scipy
b=.1403489895801544; d=.0694989324187325; k=.9149913135443741; Cdet=10.41567185825529
ag=np.arccos((1-np.sqrt(7))/2)/2; aa=1.073514862758367

def pars(a):return 1/np.tan(a),1/np.tan(2*a),1/(8*np.sin(a)**3*np.cos(a))
def geom(delta,eps=0):
    def data(a):
        angles=[a+delta,np.pi-a+delta]; pp=list(map(pars,angles)); A,B,C=pp[0];D,E,F=pp[1]
        u=np.sqrt((A-D)/(4*C+B-4*F-E)); P=(4*C+B)*u*u-A;J=np.eye(2)
        for j,(_,B,C) in enumerate(pp):
            w=(-1)**j*u; v=-w; D=(2*j-1)/(4*C*u); dx=1-2*D*B*w
            J=np.array([[dx,D],[-2*B*w+2*B*v*dx,1+2*B*v*D]])@J
        return angles,u,P,J
    a=brentq(lambda a:np.trace(data(a)[3])+1,ag-.04,ag+.04,xtol=1e-15)
    ang,u,P,J=data(a+eps);co=np.trace(J)/2;si=np.sqrt(1-co*co);l=np.sqrt(J[0,1]/si);m=(co-J[0,0])/(si*l)
    return ang,u,P,l,m

def ladd(n,j):return np.sqrt(np.prod([np.arange(1,n-j+1,dtype=float)+i for i in range(j)],axis=0))
def dress(c,h,order):
    n=len(c); N=np.arange(n); v3=-1j*aa*np.sqrt(2*h)/16*ladd(n,3)
    K3=diags([v3,v3.conj()],[-3,3],shape=(n,n),format='csr')
    v4=1j*3*aa**2*h/64*ladd(n,4)
    K4=diags([v4,3*aa**2*5*np.sqrt(3)*h/512*((2*N+1)**2+1),v4.conj()],[-4,0,4],shape=(n,n),format='csr')
    if order>=4:c=expm_multiply(-1j*K4,c)
    if order>=3:c=expm_multiply(-1j*K3,c)
    return c

def embed(c,h,N,box,u,P,l,m):
    dx=2*box/N;x=np.arange(N)*dx-box;v=(x-u)/(l*np.sqrt(h));phase=np.exp(1j*(P*(x-u)+m/l*(x-u)**2/2)/h)
    p0=np.exp(-v*v/2)*np.sqrt(dx)/(np.pi*h)**.25/np.sqrt(l);p1=np.zeros_like(p0);w=p0[:,None]*c[0]
    for j in range(1,len(c)):
        pn=np.sqrt(2/j)*v*p0-np.sqrt((j-1)/j)*p1
        w+=pn[:,None]*c[j];p1,p0=p0,pn
    w*=phase[:,None];assert np.max(abs(w.conj().T@w-np.eye(c.shape[1])))<1e-8
    return x,w

def test(c,h,delta,eps,N=16384,box=4,order=0,steps=0,ext=0):
    ang,u,P,l,m=geom(delta,eps); c=dress(c,h,order); x,w=embed(c,h,N,box,u,P,l,m); p=2*np.pi*h*fftfreq(N,2*box/N); phases=[]
    for j,a in enumerate(ang):
        A,B,C=pars(a);K=np.exp(1j*(A*x-B*x**3/3)/h)[:,None];T=2*(2*j-1)/3*p*np.sqrt(abs(p/C))+ext*np.where(p/C<0,abs(p)**1.5,0);D=np.exp(-1j*T/h)[:,None];phases.append((K,D))
    def U(v):
        for K,D in phases:v=K.conj()*ifft(D*fft(K*v,axis=0),axis=0)
        return v
    v=w.copy()
    for j in range(3):v=U(v)
    M=w.conj().T@v; z=np.diag(M);err=np.linalg.norm(v-w*z,axis=0);ph=np.angle(z/z[0]);sub=np.linalg.norm(v-w@M,axis=0)
    ret={}
    if steps:
        for j in range(2,steps+1):
            for _ in range(3):v=U(v)
            if j in [10,50,100,200,500,steps]:ret[j]=abs(np.sum(w.conj()*v,axis=0))**2
    return err,ph,sub,ret

def poly(D,n=96):
    c=np.zeros((n,3),complex);E=[]
    for j in range(3):
        m=np.arange(j,n,3);e,v=eigh_tridiagonal(b*((2*m+1)**2+1),-np.sqrt(2)*k*D*np.sqrt((m[:-1]+1)*(m[:-1]+2)*(m[:-1]+3)),select='i',select_range=(0,0));c[m,j]=v[:,0]*1j**np.arange(len(m));E.append(e[0])
    return np.array(E),c

def rotor(eps,rho,eta,nextra=60):
    r0=np.sqrt(Cdet*eps/(2*b));W=d*r0**6;h=np.sqrt(eta*W/(4*b));delta=rho*4*d*r0**3/k; n0=int(np.round(r0*r0/(2*h)-.5));f=r0*r0/(2*h)-.5-n0
    # q+ip lowers n, opposite Fourier angle convention
    M=min(n0,30); n=np.arange(n0-M,n0+31);m=n-n0;H=np.diag(eta*(m-f)**2).astype(complex)
    for j,v in [(3,-2j*rho),(6,.5)]:H+=np.diag(np.full(len(n)-j,v),-j)+np.diag(np.full(len(n)-j,np.conj(v)),j)
    E,v=eigh(H,subset_by_index=(0,5));c=np.zeros((n0+31+nextra,6),complex);c[n,:]=v
    return h,delta,W,f,n0,E,c

if __name__=='__main__':
    print(np.__version__,scipy.__version__,flush=True)
    for D in [.5,1.,1.5]:
        E,c=poly(D); print('poly',D,E,'width',np.ptp(E),flush=True)
        for h in [.001,.00025,.0000625,.000015625]:
            N=2**int(np.ceil(np.log2(4/h)))
            err,ph,sub,_=test(c,h,D*np.sqrt(h),0,N,box=2,order=0)
            print(h,N,'err/h',err/h,'phase/h',ph/h,'pred',-(E-E[0]),'sub/h',sub/h,flush=True)
        if D<=1:
            h=.00025;N=32768
            err,ph,sub,ret=test(c,h,D*np.sqrt(h),0,N,box=2,steps=200); print('long',D,h,ret,flush=True)
            print('control',test(c,h,D*np.sqrt(h),0,65536,box=2.5)[:3],flush=True)
    for rho in [0,.1]:
        for eps in [.0004,.0001]:
            h,delta,W,f,n0,E,c=rotor(eps,rho,.04,nextra=35);N=2**int(np.ceil(np.log2(4/h)))
            print('rotor',rho,eps,h,delta,'f',f,'n0',n0,'E',E,'scale',W/h,N,flush=True)
            for order in [0,3,4]:
                err,ph,sub,ret=test(c,h,delta,eps,N,box=1.5,order=order); print('order',order,'err/scale',err/(W/h),'phase/scale',ph/(W/h),'pred',-(E-E[0]),'sub/scale',sub/(W/h),flush=True)
            if eps==.0004:
                print('control',test(c,h,delta,eps,2*N,box=2,order=4)[:3],flush=True)
                print('long',test(c,h,delta,eps,N,box=1.5,order=4,steps=100)[3],flush=True)
