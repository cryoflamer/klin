import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'79'))
from probe import *
from precision import seeds
from scipy.linalg import solve as lsolve
omega=-(3-np.sqrt(5))/2
output=Path('/tmp/klin80');output.mkdir(exist_ok=True)

def shiftmat(N,shift):
 t=np.arange(N)/N;m=np.fft.fftfreq(N,1/N);return (np.exp(2j*np.pi*(t[:,None]+shift)*m)@np.exp(-2j*np.pi*m[:,None]*t[None,:])/N).real
def ev(z,t):
 N=len(z);m=np.fft.fftfreq(N,1/N);return (np.exp(2j*np.pi*np.asarray(t)[:,None]*m)@np.fft.fft(z,axis=0)/N).real
def apply(z,k):
 out=np.empty_like(z);JJ=np.empty((len(z),2,2))
 for i in range(len(z)):out[i],JJ[i]=it(z[i],k,5,1)
 return out,JJ
def fit(z,k,w=omega):
 N=len(z);S=shiftmat(N,w);base=z.copy();tang=np.fft.ifft(2j*np.pi*np.fft.fftfreq(N,1/N)[:,None]*np.fft.fft(z,axis=0),axis=0).real;tang/=np.linalg.norm(tang);normal=tang[:,::-1]*np.array([-1.,1.]);lam=0.;idx=np.arange(N)
 def residual(z,l):
  out,J=apply(z,k);return out-S@z+l*normal,J
 for j in range(20):
  R,J=residual(z,lam);err=np.max(abs(R));phase=np.sum((z-base)*tang)
  if err<4e-14:break
  A=np.zeros((2*N+1,2*N+1));A[:-1,:-1]=-np.kron(S,np.eye(2));A[2*idx,2*idx]+=J[:,0,0];A[2*idx,2*idx+1]+=J[:,0,1];A[2*idx+1,2*idx]+=J[:,1,0];A[2*idx+1,2*idx+1]+=J[:,1,1];A[:-1,-1]=normal.ravel();A[-1,:-1]=tang.ravel()
  try:dx=lsolve(A,-np.r_[R.ravel(),phase],check_finite=False)
  except Exception:return z,lam,err,j
  for s in 2.**-np.arange(10):
   new=z+s*dx[:-1].reshape(N,2);l=lam+s*dx[-1];R1,_=residual(new,l)
   if np.max(abs(R1))<err:z,lam=new,l;break
  else:break
 return z,lam,err,j
def diag(z,k,w=omega):
 N=len(z);t=np.arange(8*N)/(8*N)+.123/(8*N);zz=ev(z,t);out,_=apply(zz,k);R=np.max(abs(out-ev(z,t+w)));dt=np.fft.ifft(2j*np.pi*np.fft.fftfreq(N,1/N)[:,None]*np.fft.fft(z,axis=0),axis=0).real;center=np.mean(z,axis=0);area=np.mean((z[:,0]-center[0])*dt[:,1]);tail=np.max(abs(np.fft.fft(z-center,axis=0)[N//2-4:N//2+5]))/N
 return R,area,tail
if __name__=='__main__':
 n,p,a,b=seeds[6];z0,J=solve(np.array(a,dtype=float),1.497,n,1);pts=orbit(z0,1.497,n,1)[::5];q=n//5;z=np.empty_like(pts);z[(-p*np.arange(q))%q]=pts
 for N in [89,129,257,513]:
  z,lam,err,j=fit(ev(z,np.arange(N)/N),1.497);print('start',N,lam,err,j,diag(z,1.497),flush=True)
 np.save(output/'curve0.npy',z)
 for k in np.arange(1.497025,1.497525,.000025):
  z,lam,err,j=fit(z,k);D=diag(z,k);print('cont',k,lam,err,j,D,flush=True)
  if err>1e-10 or D[0]>1e-5:break
  np.save(output/('curve_'+str(round(k,6))+'.npy'),z)
