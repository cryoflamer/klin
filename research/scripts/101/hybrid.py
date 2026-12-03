import numpy as np
from scipy.linalg import eigh
import scipy
M=2.; O=2.; a=.4; K=3.; K0=12.; A=K+K0-M*O**2; Ceff=K*(K0-M*O**2)/A; h0=Ceff*a*a/O

def branch(m,k,mode):
    b=2*np.sin(k*a/2); db=a*np.cos(k*a/2)
    if mode=='gradient':
        B=np.array([[m*O**2+K*b*b,-K*b],[-K*b,K+K0]])
        Bp=np.array([[2*K*b*db,-K*db],[-K*db,0.]])
    else:
        B=np.array([[m*O**2+K,-K],[-K,M*O**2+K+Ceff*b*b]])
        Bp=np.array([[0.,0.],[0.,2*Ceff*b*db]])
    masses=np.diag([m,M]); lam,U=eigh(B,masses); w=np.sqrt(lam[0]); u=U[:,0]; vg=u@Bp@u/(2*w)
    return w,vg,M*u[1]**2

def ring(m,N,mode):
    E=np.eye(N); G=np.roll(E,-1,axis=0)-E
    if mode=='gradient':
        B=np.block([[m*O**2*E+K*G.T@G,-K*G.T],[-K*G,(K+K0)*E]])
    else:
        B=np.block([[(m*O**2+K)*E,-K*E],[-K*E,(M*O**2+K)*E+Ceff*G.T@G]])
    mass=np.r_[np.full(N,m),np.full(N,M)]; w=np.sqrt(eigh(B/np.sqrt(mass[:,None]*mass[None,:]),eigvals_only=True))
    # independent Bloch eigenvalues (both branches)
    wb=[]
    for k in 2*np.pi*np.fft.fftfreq(N,a):
        b=2*np.sin(k*a/2)
        if mode=='gradient': Bk=[[m*O**2+K*b*b,-K*b],[-K*b,K+K0]]
        else: Bk=[[m*O**2+K,-K],[-K,M*O**2+K+Ceff*b*b]]
        wb.extend(np.sqrt(eigh(Bk,np.diag([m,M]),eigvals_only=True)))
    return np.max(abs(w-np.sort(wb)))

print('versions',np.__version__,scipy.__version__,'Ceff,h0',Ceff,h0)
for m in [.5,1.,2.,5.,10.]:
    for mode in ['ordinary','gradient']:
        k=.01; w,v,f=branch(m,k,mode)
        print('mass',m,mode,'hP',m*v/k,'hE',m*v*v/(2*(w-O)),'host',f,'limit',h0*(m/(m+M) if mode=='ordinary' else 1),'ringerr',ring(m,64,mode))
for m in [.5,2.,10.]:
    for k in [.05,.2,.8,1.6]:
        w,v,f=branch(m,k,'gradient'); print('finite',m,k,m*v/k,m*v*v/(2*(w-O)),f)
# One localized guest coupled to the displacement difference on two host sites.
# Same host chain for all masses. No periodic array of guests in this control.
for N in [64,128,256]:
    E=np.eye(N); G=np.roll(E,-1,axis=0)-E; d=G[0]; B0=M*O**2*E+Ceff*G.T@G
    lo=O; hi=np.sqrt(O*O+4*Ceff/M)
    for m in [.5,2.,10.]:
        B=np.zeros((N+1,N+1)); B[:N,:N]=B0+K*np.outer(d,d); B[:N,N]=B[N,:N]=-K*d; B[N,N]=m*O**2+K
        mass=np.r_[np.full(N,M),m]; w,U=eigh(B/np.sqrt(mass[:,None]*mass[None,:])); w=np.sqrt(w); j=np.argmax(U[-1,:]**2); ipr=np.sum(U[:,j]**4)
        # Compare eigenvalue counts below a point within host band.
        w0=np.sqrt(eigh(B0/M,eigvals_only=True)); grid=np.linspace(lo,hi,201); dc=np.max(abs(np.searchsorted(w,grid,side='right')-np.searchsorted(w0,grid,side='right')))
        print('single',N,m,'dominant',w[j],'guestfraction',U[-1,j]**2,'ipr',ipr,'countdiff',dc,'hostband',lo,hi)
