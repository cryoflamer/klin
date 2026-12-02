import numpy as np
from scipy.optimize import brentq,linear_sum_assignment
from scipy.linalg import eigh
from scipy.fft import fft,ifft,fftfreq
import scipy,sys
b=.1403489895801544; d=.0694989324187325; k=.9149913135443741; Cdet=10.41567185825529
ag=np.arccos((1-np.sqrt(7))/2)/2

def pars(a):return 1/np.tan(a),1/np.tan(2*a),1/(8*np.sin(a)**3*np.cos(a))
def geom(delta,eps):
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

def run(eps,rho,eta,n,N,box=1.5,ext=0,extended=1):
    r0=np.sqrt(Cdet*eps/(2*b));W=d*r0**6;h=np.sqrt(eta*W/(4*b));delta=rho*4*d*r0**3/k; n0=int(np.round(r0*r0/(2*h)-.5));f=r0*r0/(2*h)-.5-n0;scale=W/h
    ang,u,P,l,m=geom(delta,eps);dx=2*box/N;x=np.arange(N)*dx-box;p=2*np.pi*h*fftfreq(N,dx);v=(x-u)/(l*np.sqrt(h));phase=np.exp(1j*(P*(x-u)+m/l*(x-u)**2/2)/h)
    B=np.empty((N,n),complex);p0=np.exp(-v*v/2)*np.sqrt(dx)/(np.pi*h)**.25/np.sqrt(l);p1=np.zeros_like(p0);B[:,0]=p0*phase
    for j in range(1,n):
        pn=np.sqrt(2/j)*v*p0-np.sqrt((j-1)/j)*p1;B[:,j]=pn*phase;p1,p0=p0,pn
    gram=np.max(abs(B.conj().T@B-np.eye(n))); assert gram<1e-8,gram
    phases=[]
    for j,a in enumerate(ang):
        A,Bb,C=pars(a)
        xx=x.astype(np.longdouble if extended else np.float64); pp=p.astype(np.longdouble if extended else np.float64)
        if extended:
            A,Bb,C=map(np.longdouble,(A,Bb,C)); hh=np.longdouble(h)
            # Exact grid construction in extended precision, including frequency factor.
            xx=np.arange(N,dtype=np.longdouble)*(2*np.longdouble(box)/N)-np.longdouble(box)
            pp=np.longdouble(2)*np.arccos(np.longdouble(-1))*hh*np.r_[np.arange(N//2),np.arange(-N//2,0)].astype(np.longdouble)/(2*np.longdouble(box))
        else:hh=h
        K=np.exp(1j*(A*xx-Bb*xx**3/3)/hh).astype(complex)[:,None];T=np.asarray(2*(2*j-1),dtype=pp.dtype)/3*pp*np.sqrt(abs(pp/C))+ext*np.where(pp/C<0,abs(pp)**1.5,0);phases.append((K,np.exp(-1j*T/hh).astype(complex)[:,None]))
    def U(v):
        for K,D in phases:v=K.conj()*ifft(D*fft(K*v,axis=0),axis=0)
        return v
    def G(v):return U(U(U(v)))
    H=np.diag(eta*(np.arange(n)-n0-f)**2).astype(complex)
    for j,v in [(3,-2j*rho),(6,.5)]:H+=np.diag(np.full(n-j,v),-j)+np.diag(np.full(n-j,np.conj(v)),j)
    E,c=eigh(H,subset_by_index=(0,5));M=np.empty((n,n),complex)
    for j in range(0,n,8):M[:,j:j+8]=B.conj().T@G(B[:,j:j+8])
    ref=np.angle(np.trace(c.conj().T@M@c));A=M*np.exp(-1j*ref);e,v=eigh(1j*(A-A.conj().T)/2/scale);score=abs(c.conj().T@v)**2;ii,jj=linear_sum_assignment(-score);cc=v[:,jj];Q=B@cc;V=G(Q);z=np.sum(Q.conj()*V,axis=0);err=np.linalg.norm(V-Q*z,axis=0);ph=-np.angle(z/z[0])/scale
    # Rayleigh Ritz of two-hit operator in selected span, to separate near-degeneracy
    V1=U(Q);U6=Q.conj().T@V1;ev,T=np.linalg.eig(U6);Q2=Q@T;Q2/=np.linalg.norm(Q2,axis=0);V2=G(Q2);zz=np.sum(Q2.conj()*V2,axis=0);err2=np.linalg.norm(V2-Q2*zz,axis=0);errU=np.linalg.norm(U(Q2)-Q2*np.sum(Q2.conj()*U(Q2),axis=0),axis=0);ph2=-np.angle(zz/zz[0])/scale;ph2-=min(ph2)
    print('case',eps,rho,eta,n,N,box,ext,'h',h,'f',f,'scale',scale,'gram',gram,flush=True)
    print('pred',E-E[0],'raw overlap',score[ii,jj],'err',err,'ph',ph,flush=True)
    print('U diag err',err2,'errU',errU,'ph',np.sort(ph2),'width3',np.sort(ph2)[2],'gap',np.sort(ph2)[3]-np.sort(ph2)[2],'width6',max(ph2), 'tail',np.linalg.norm(cc[-8:],axis=0),flush=True)
    return np.sort(ph2),max(err2)
if __name__=='__main__':
    print(np.__version__,scipy.__version__,flush=True)
    for arg in sys.argv[1:]:
        e,r,t,n,N,*more=map(float,arg.split(','));run(e,r,t,int(n),int(N),*more)
