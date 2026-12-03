from local import *
from scipy.fft import next_fast_len
from scipy.interpolate import CubicSpline

def test(z,k,h):
 zz,x,v,w,*_=localrun(z,k,h,8192,90)
 N=2*next_fast_len(int(np.ceil(1.25/h)));P=(np.arange(N)-N//2)*h;t=2*np.pi*fftfreq(N);pc=np.clip(P,-1,1);B=2*(pc*np.arcsin(pc)+np.sqrt(np.maximum(0,1-pc*pc))-1)+np.pi*np.maximum(abs(P)-1,0)
 a=np.exp(1j*k*(1-np.cos(t))/h);b=np.exp(1j*B/h);ix=(-np.arange(N))%N
 psi=np.exp(-(P-z[0])**2/(2*h)+1j*z[1]*(P-z[0])/h);psi/=np.linalg.norm(psi)
 for _ in range(5):psi=b*ifft(a*fft(psi[ix]))
 target=zz[0]+np.sqrt(h)*x;i=np.flatnonzero((P>=target.min()-4*h)&(P<=target.max()+4*h));env=psi[i]*np.exp(-1j*zz[1]*(P[i]-zz[0])/h);f=CubicSpline(P[i],env)(target);f/=np.linalg.norm(f);ov=np.vdot(f,w);print('global check',h,N,'overlap',abs(ov),'norm defect',np.linalg.norm(w-f*ov/abs(ov)),'outside',1-np.sum(abs(psi[i])**2),flush=True)
if __name__=='__main__':
 for args in [DATA[0],DATA[-1]]:
  k,D,E,cen,z,c,phi=barrier(*args);test(canonical(z),k,1e-6)
