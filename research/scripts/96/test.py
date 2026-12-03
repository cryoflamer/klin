import numpy as np
from scipy.integrate import quad
from numpy import pi

def profiles(k,which):
 if which=='id':
  A=lambda q:k*q; VA=lambda q:k*q*q/2; B=lambda p:2*p; VB=lambda p:p*p
 else:
  A=lambda q:k*np.sin(q); VA=lambda q:k*(1-np.cos(q)); B=lambda p:2*np.arcsin(p); VB=lambda p:2*(p*np.arcsin(p)+np.sqrt(1-p*p)-1)
 ef=lambda u:A(-np.arcsin(u))/np.sqrt(1-u*u)
 ea=lambda u:B(-u)+2*np.arcsin(u)
 Hf=lambda u:-VA(-np.arcsin(u))
 Ha=lambda u:-VB(-u)+2*(u*np.arcsin(u)+np.sqrt(1-u*u)-1)
 return A,VA,B,VB,ef,ea,Hf,Ha

def ray(p,q,k,which):
 A,VA,B,VB,ef,ea,Hf,Ha=profiles(k,which)
 v=np.array([-np.cos(q),-np.sin(q)]); n=np.array([-v[1],v[0]]);r=p*n-np.sqrt(1-p*p)*v
 L1=-r[0]/v[0];r=r+L1*v; assert L1>0 and abs(r[1])<1
 v[0]*=-1;u=v[1];s1=ef(u);r[1]+=s1;assert abs(r[1])<1
 L2=-r@v+np.sqrt((r@v)**2+1-r@r);r=r+L2*v;assert L2>0 and r[0]>0
 r/=np.linalg.norm(r);t=np.array([-r[1],r[0]]);u2=t@v;v=v-2*(r@v)*r
 s2=ea(u2);c,s=np.cos(s2),np.sin(s2);rot=np.array([[c,-s],[s,c]]);r=rot@r;v=rot@v;assert r[0]>0 and r@v<0
 pp=np.array([-v[1],v[0]])@r;qq=np.arctan2(-v[1],-v[0]);P=A(q)-p;Q=B(P)-q
 assert max(abs(pp-P),abs(qq-Q))<1e-12
 assert abs(Hf(u)-quad(ef,0,u,epsabs=1e-13)[0])<1e-12 and abs(Ha(u2)-quad(ea,0,u2,epsabs=1e-13)[0])<1e-12
 free=L1+L2;corrected=free+u*s1-Hf(u)+u2*s2-Ha(u2)
 exact=2+np.sqrt(1-p*p)-np.sqrt(1-P*P)+VA(q)+VB(P)-P*B(P)
 return pp,qq,free,corrected,abs(corrected-exact)

for kind in ['id','sin']:
 err=0;N=0
 for k in [.2,1.,1.6]:
  for a in np.linspace(0,2*pi,101,endpoint=False):
   p=.08*np.cos(a);q=p+.08*np.sin(a)
   _,_,_,_,e=ray(p,q,k,kind);err=max(err,e);N+=1
 print(kind,N,'max ray action error',err)
for rad in [.005,.02,.05,.1,.2]:
 rows=[]
 for a in np.linspace(0,2*pi,101,endpoint=False):
  p=rad*np.cos(a);q=p+rad*np.sin(a);p0,q0=p,q;free=cor=0.
  for i in range(4):p,q,l,L,e=ray(p,q,1.,'id');free+=l;cor+=L
  rows.append([free,cor,max(abs(p-p0),abs(q-q0))])
 a=np.array(rows);print('cycle',rad,'free mean',a[:,0].mean(),'free min/max',a[:,0].min(),a[:,0].max(),'corrected err',max(abs(a[:,1]-8)),'closure',a[:,2].max())

# Fourier representation of a locally homogeneous phase mirror on a line.
N=32768;u=np.linspace(-.8,.8,N,endpoint=False);du=u[1]-u[0];_,_,_,_,ef,ea,Hf,Ha=profiles(1.,'id')
for kap in [1000.,3000.,10000.]:
 x=2*pi*np.fft.fftshift(np.fft.fftfreq(N,du))/kap
 for name,ell,H in [('flat',ef,Hf),('arc',ea,Ha)]:
  for u0 in [-.3,.15]:
   a=np.exp(-.5*((u-u0)/.003)**2);psi=np.fft.fftshift(np.fft.ifft(a*np.exp(-1j*kap*H(u))));w=abs(psi)**2;mean=x@w/w.sum();pred=np.sum(a*a*ell(u))/np.sum(a*a)
   print('packet',kap,name,u0,'centroid',mean,'weighted',pred,'central',ell(u0),'err',abs(mean-pred))
