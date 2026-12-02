import numpy as np
from scipy.optimize import brentq,linear_sum_assignment
from scipy.linalg import eigh
from scipy.fft import fft,ifft,fftfreq
from scipy.special import airy,airye
import sys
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

def run(rho,N,n,box):
    eps=.0004;eta=.04;r0=np.sqrt(Cdet*eps/(2*b));W=d*r0**6;h=np.sqrt(eta*W/(4*b));delta=rho*4*d*r0**3/k;n0=int(np.round(r0*r0/(2*h)-.5));f=r0*r0/(2*h)-.5-n0;scale=W/h
    ang,u,P,l,m=geom(delta,eps);dx=2*box/N;x=np.arange(N)*dx-box;p=2*np.pi*h*fftfreq(N,dx);v=(x-u)/(l*np.sqrt(h));phase=np.exp(1j*(P*(x-u)+m/l*(x-u)**2/2)/h)
    B=np.empty((N,n),complex);p0=np.exp(-v*v/2)*np.sqrt(dx)/(np.pi*h)**.25/np.sqrt(l);p1=np.zeros_like(p0);B[:,0]=p0*phase
    for j in range(1,n):
        pn=np.sqrt(2/j)*v*p0-np.sqrt((j-1)/j)*p1;B[:,j]=pn*phase;p1,p0=p0,pn
    gram=np.max(abs(B.conj().T@B-np.eye(n)));assert gram<1e-8
    phases=[]
    for j,a in enumerate(ang):
        A,Bb,C=pars(a);g=(1-2*j)*np.cos(a);gn=np.sign(g)
        xx=np.arange(N,dtype=np.longdouble)*(2*np.longdouble(box)/N)-np.longdouble(box);hh=np.longdouble(h);pp=2*np.arccos(np.longdouble(-1))*hh*np.r_[np.arange(N//2),np.arange(-N//2,0)].astype(np.longdouble)/(2*np.longdouble(box))
        K=np.exp(1j*(np.longdouble(A)*xx-np.longdouble(Bb)*xx**3/3)/hh).astype(complex)[:,None];T=np.longdouble(2*(2*j-1))/3*pp*np.sqrt(abs(pp/C));D0=np.exp(-1j*T/hh).astype(complex)
        en=np.sin(a)*np.cos(a)*p; z=-en/(abs(g)**(2/3)*(h*h/2)**(1/3));D1=np.empty(N,complex);neg=z<=0;ai,_,bi,_=airy(z[neg]);D1[neg]=(bi+1j*gn*ai)/(bi-1j*gn*ai)
        ai,_,bi,_=airye(z[~neg]);ratio=ai/bi*np.exp(-4/3*z[~neg]**1.5);D1[~neg]=(1+1j*gn*ratio)/(1-1j*gn*ratio)
        D1*=np.exp(-1j*gn*np.pi/2);assert np.max(abs(abs(D1)-1))<1e-14
        phases.append((K,D0[:,None],D1[:,None]))
    H=np.diag(eta*(np.arange(n)-n0-f)**2).astype(complex)
    for j,v in [(3,-2j*rho),(6,.5)]:H+=np.diag(np.full(n-j,v),-j)+np.diag(np.full(n-j,np.conj(v)),j)
    E,c=eigh(H,subset_by_index=(0,5))
    print('rho',rho,'N',N,'n',n,'box',box,'h',h,'delta',delta,'scale',scale,'f',f,flush=True)
    for variant in [1,2]:
        def U(v):
            for K,D0,D1 in phases:v=K.conj()*ifft((D0 if variant==1 else D1)*fft(K*v,axis=0),axis=0)
            return v
        def G(v):return U(U(U(v)))
        M=np.empty((n,n),complex)
        for j in range(0,n,8):M[:,j:j+8]=B.conj().T@G(B[:,j:j+8])
        A=M*np.exp(-1j*np.angle(np.trace(c.conj().T@M@c))); e,v=eigh(1j*(A-A.conj().T)/2/scale);score=abs(c.conj().T@v)**2;ii,jj=linear_sum_assignment(-score);Q=B@v[:,jj];ev,T=np.linalg.eig(Q.conj().T@U(Q));Q=Q@T;Q/=np.linalg.norm(Q,axis=0);V=G(Q);z=np.sum(Q.conj()*V,axis=0);err=np.linalg.norm(V-Q*z,axis=0);ph=-np.angle(z/z[0])/scale;ph=np.sort(ph-min(ph));print('variant',variant,'maxerr',max(err),'phase',ph,'gap',ph[3]-ph[2],'width3',ph[2],'width6',ph[5],flush=True)
if __name__=='__main__':
    for arg in sys.argv[1:]:
        r,N,n,box=map(float,arg.split(','));run(r,int(N),int(n),box)
