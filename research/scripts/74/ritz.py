from probe import *
from scipy.optimize import linear_sum_assignment

def ritz(D,h,n,N,box=2,ext=0,steps=0):
    E,c=poly(D,n);ang,u,P,l,m=geom(D*np.sqrt(h));x,B=embed(np.eye(n,dtype=complex),h,N,box,u,P,l,m);p=2*np.pi*h*fftfreq(N,2*box/N);phases=[]
    for j,a in enumerate(ang):
        A,Bb,C=pars(a);K=np.exp(1j*(A*x-Bb*x**3/3)/h)[:,None];T=2*(2*j-1)/3*p*np.sqrt(abs(p/C))+ext*np.where(p/C<0,abs(p)**1.5,0);phases.append((K,np.exp(-1j*T/h)[:,None]))
    def G(v):
        for _ in range(3):
            for K,Dd in phases:v=K.conj()*ifft(Dd*fft(K*v,axis=0),axis=0)
        return v
    M=np.empty((n,n),complex)
    for j in range(0,n,8):M[:,j:j+8]=B.conj().T@G(B[:,j:j+8])
    ref=np.angle(M[0,0]);A=M*np.exp(-1j*ref);H=1j*(A-A.conj().T)/2/h
    e,v=eigh(H);score=abs(c.conj().T@v)**2;ii,jj=linear_sum_assignment(-score);cc=v[:,jj];W=B@cc;V=G(W);z=np.sum(W.conj()*V,axis=0);err=np.linalg.norm(V-W*z,axis=0);phase=np.angle(z/z[0]);ret={}
    if steps:
        for j in range(2,steps+1):
            V=G(V)
            if j in [10,50,100,200,500,steps]:ret[j]=abs(np.sum(W.conj()*V,axis=0))**2
    print('ritz',D,h,n,N,box,ext,'overlap',score[ii,jj],'residual',err,'phase/h',phase/h,'width',np.ptp(phase),'tail',np.linalg.norm(cc[-6:],axis=0),'ret',ret,flush=True)
    return phase,err
if __name__=='__main__':
    for D in [1.,1.5]:
        for n in [48,72,96]:ritz(D,.00025,n,32768)
        ritz(D,.00025,96,65536,2.5,steps=200)
        ritz(D,.00025,96,32768,2,ext=1)
