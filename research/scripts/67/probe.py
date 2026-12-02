import numpy as np
import scipy
from scipy.special import eval_hermite, factorial

def params(a):
    return 1/np.tan(a),1/np.tan(2*a),1/(8*np.sin(a)**3*np.cos(a))
def orbit(a,b):
    A,B,C=params(a); D,E,F=params(b)
    u=np.sqrt((A-D)/(4*C+B-4*F-E)); p=(4*C+B)*u*u-A
    return np.array([u,p])
def kick(z,a,j):
    A,B,C=params(a);u,p=z; w=p+A-B*u*u
    v=u+(-1 if j==0 else 1)*np.sqrt(w/C)
    return np.array([v,w-A+B*v*v])
def jac(z,a,j):
    A,B,C=params(a); u,p=z; w=p+A-B*u*u; v=kick(z,a,j)[0]; d=(-1 if j==0 else 1)/(2*C*np.sqrt(w/C))
    return np.array([[1,0],[2*B*v,1]])@np.array([[1,d],[0,1]])@np.array([[1,0],[-2*B*u,1]])
def matrices(a,b):
    z=orbit(a,b); v=kick(z,a,0); assert np.max(abs(kick(v,b,1)-z))<1e-12
    J=jac(v,b,1)@jac(z,a,0); return z,J
def calc(a,b,h,N,L,nstates=6,steps=4,extension=0):
    z,J=matrices(a,b); dx=2*L/N; x=np.arange(N)*dx-L; p=2*np.pi*h*np.fft.fftfreq(N,dx)
    phases=[]
    for j,eta in enumerate([a,b]):
        A,B,C=params(eta); G=A*x-B*x**3/3
        T=2*(-1 if j==0 else 1)/3*p*np.sqrt(abs(p/C))
        if extension: T+=extension*np.where(p/C<0,abs(p)**1.5,0)
        phases.append((np.exp(1j*G/h)[:,None],np.exp(-1j*T/h)[:,None]))
    t=(x-z[0])/np.sqrt(h); gauss=np.exp(-t*t/2+1j*z[1]*(x-z[0])/h)*np.sqrt(dx)/(np.pi*h)**.25
    psi=np.column_stack([gauss*eval_hermite(n,t)/np.sqrt(2**n*factorial(n)) for n in range(nstates)])
    assert np.max(abs(psi.conj().T@psi-np.eye(nstates)))<1e-9
    v=psi.copy(); results=[]; mats=[]
    for i in range(steps):
        for K,D in phases:
            v=K.conj()*np.fft.ifft(D*np.fft.fft(K*v,axis=0),axis=0)
        M=psi.conj().T@v; mats.append(M)
        results.append((np.abs(np.diag(M))**2, np.linalg.norm(M,axis=0)**2))
    return J,results,mats

if __name__=='__main__':
    ag=.5*np.arccos((1-np.sqrt(5))/2); a=np.deg2rad(70); t=1/np.tan(a); b=a+np.arctan((t+np.sqrt(4+t*t))/2)
    configs=[('gold',ag,np.pi-ag),('sym-2',ag-np.deg2rad(2),np.pi-ag+np.deg2rad(2)),('sym+2',ag+np.deg2rad(2),np.pi-ag-np.deg2rad(2)),('asym curve',a,b),('sym70',a,np.pi-a)]
    for name,aa,bb in configs:
        print(name,np.rad2deg([aa,bb]),'orbit',orbit(aa,bb),'J',matrices(aa,bb)[1].ravel())
        for h in [0.004,0.001,0.00025]:
            J,r,m=calc(aa,bb,h,32768,4.)
            print(h,'r1',r[0][0][:4],'r2',r[1][0][:4],'r4',r[3][0][:4], 'leak2',1-r[1][1][:4])
    for name,aa,bb in [('gold',ag,np.pi-ag),('asym',a,b)]:
        print(name)
        for h in [.004,.001,.00025,.0000625]:
            J,r,m=calc(aa,bb,h,65536,4.,steps=8)
            print('h',h,'def2/h2', (1-r[1][0][:4])/h**2,'r8',r[7][0][:4], 'relative phases1',np.angle(np.diag(m[0]) / m[0][0,0]),'relative phases2/h',np.angle(np.diag(m[1]) / m[1][0,0])/h)
            if h==.00025:
                for N,L,ext in [(32768,4.,0),(65536,5.,0),(65536,4.,1),(65536,4.,-1)]:
                    j,rr,mm=calc(aa,bb,h,N,L,steps=8,extension=ext)
                    print(N,L,ext,'max difference amplitude',max(np.max(abs(x-y)) for x,y in zip(m,mm)))
        print('J2-I',np.linalg.norm(J@J-np.eye(2)))
    print(np.__version__,scipy.__version__)
