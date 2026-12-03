import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'92'))
from curve import interp,mapv,np

def data(Z,k):
 p,y=Z.T.copy();t0=np.arcsin(p)+y;L=np.zeros(len(p))
 for _ in range(5):
  t=np.arcsin(p)+y;u=k*np.sin(t)-p;X=np.arcsin(u);L+=2*(1-np.cos(X))-k*(1-np.cos(t));p,y=u,X-t
 return L,t0

def check(path,k,nu):
 Z=np.load(path);N=len(Z);m=np.fft.fftfreq(N)*N;d=lambda a:np.fft.ifft(2j*np.pi*m*np.fft.fft(a)).real
 L,t=data(Z,k);B=L.mean();a=Z[:,0]*d(t);S=a.mean();coef=np.fft.fft(a-S);coef[0]=0;coef[1:]/=(2j*np.pi*m[1:]);chi=np.fft.ifft(coef).real
 theta=(np.arange(8*N)+.37)/(8*N);z=interp(Z,theta);l,_=data(z,k);c=interp(chi[:,None],theta)[:,0];cp=interp(chi[:,None],theta+nu)[:,0];res=l-B-cp+c
 w,_,mh,fl=mapv(z,k);defect=np.max(abs(w-interp(Z,theta+nu)));J=S/(2*np.pi)
 print('curve',path,k,nu,N,'B',B,'J',J,'hmargin',mh,'flight',fl,'defect',defect,'chi range',np.ptp(chi),'cocycle residual',max(abs(res)),flush=True)
 for ratio in [.1,1.,10.]:
  h=ratio*abs(J)
  # eigenfunction e^{-i chi/h+2pi i n theta}; compare L-B phase to avoid large common phase
  errs=[]
  for n in [-2,0,3]:
   g=np.exp(-1j*c/h+2j*np.pi*n*theta);gp=np.exp(-1j*cp/h+2j*np.pi*n*(theta+nu));v=np.exp(1j*(l-B)/h)*gp;target=np.exp(2j*np.pi*n*nu)*g;errs.append(np.max(abs(v-target)))
  print('ratio',ratio,'center eigenphase modulo2pi',np.angle(np.exp(1j*B/h)),'max errs',errs,flush=True)
if __name__=='__main__':check(sys.argv[1],float(sys.argv[2]),float(sys.argv[3]))
