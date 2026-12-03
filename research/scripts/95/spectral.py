import sys
from pathlib import Path
# Reuse the validated lens chart from Research 92.
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'92'))
from scan import parent, np, njit
from scipy.optimize import minimize_scalar
from scipy.signal import windows
import json
@njit
def trajectory(z,k,N):
    pts=np.empty((N,2)); margin=1.; flight=2.; Lsum=np.empty(N)
    p,y=z
    for j in range(N):
        pts[j,0]=p;pts[j,1]=y;Lsum[j]=0.
        for i in range(5):
            t=np.arcsin(p)+y;Q=np.sqrt(1-p*p);vx=-np.cos(t);vy=-np.sin(t)
            wx=-k-p*vy-Q*vx;wy=p*vx-Q*vy;h=1-wx*wx-wy*wy;B=wx*vx+wy*vy
            if h<=0:return pts,Lsum,-1.,-1.
            ell=-B+np.sqrt(B*B+h);margin=min(margin,h);flight=min(flight,ell,2*Q-ell)
            u=k*np.sin(t)-p
            if abs(u)>=1:return pts,Lsum,-1.,-1.
            X=np.arcsin(u);Lsum[j]+=2*(1-np.cos(X))-k*(1-np.cos(t));p,y=u,X-t
    return pts,Lsum,margin,flight

def spectrum(v):
    N=len(v);w=windows.hann(N,sym=False);s=w*(v[:,0]+1j*v[:,1]);s-=s.mean();fft=np.fft.fft(s);ix=np.argmax(abs(fft[1:]))+1;f0=np.fft.fftfreq(N)[ix];j=np.arange(N)
    s=s*np.exp(-2j*np.pi*f0*j)
    r=minimize_scalar(lambda b:-abs(np.dot(s,np.exp(-2j*np.pi*b*j/N)))**2,bounds=(-1,1),method='bounded',options={'xatol':1e-12})
    return f0+r.x/N,abs(np.dot(s,np.exp(-2j*np.pi*r.x*j/N)))/w.sum()

def area(v):
    ang=np.arctan2(v[:,1],v[:,0]);ix=np.argsort(ang);q=v[ix];return abs(np.sum(q[:,0]*np.roll(q[:,1],-1)-q[:,1]*np.roll(q[:,0],-1)))/2, np.max(np.diff(np.r_[ang[ix],ang[ix[0]]+2*np.pi]))

def run(k,N,n):
    cen,_,C=parent(k);Ci=np.linalg.inv(C);assert abs(np.linalg.det(C)-1)<1e-12
    for r2 in np.linspace(.0005**2,.0024**2,n):
        z=cen+Ci@np.array([np.sqrt(r2),0.]);pts,L,h,fl=trajectory(z,k,N);assert h>0 and fl>0
        v=(pts-cen)@C.T;f,amp=spectrum(v);f2,_=spectrum(v[:N//2]);A,g=area(v);A2,_=area(v[:N//2]);ang=np.arctan2(v[:,1],v[:,0]);wind=np.mean(np.angle(np.exp(1j*np.diff(ang))))/(2*np.pi)
        print(json.dumps(dict(k=k,N=N,r2=r2,J=A/(2*np.pi),Jhalf=A2/(2*np.pi),f=f,fhalf=f2,amp=amp,wind=wind,B=float(np.dot(L,windows.hann(N,sym=False))/ (N/2)),Bhalf=float(np.dot(L[:N//2],windows.hann(N//2,sym=False))/(N/4)),margin=h,flight=fl,angular_gap=g)),flush=True)
if __name__=='__main__':run(float(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]))
