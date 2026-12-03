import numpy as np
from scipy.fft import fft,ifft,fftfreq
from scipy.special import ndtr
from shapely.geometry import Polygon,Point
from numpy.polynomial.legendre import leggauss
import scipy,shapely
DATA=[(275,21,'-0.90460097102837744770697','-0.907892872409336843264508'),(445,34,'-0.907884241345448313843118','-0.904607092712186679779347'),(1165,89,'-0.904606313937526504167761','-0.90788833040211416643586'),(1885,144,'-0.907888735960089195168019','-0.904605888752919207979925')]
def F(z,k):
 p,y=z.T;t=np.arcsin(p)+y;u=k*np.sin(t)-p;return np.stack((u,np.arcsin(u)-t),axis=-1)
def G(z,k):
 for _ in range(5):z=F(z,k)
 return z
def Gi(z,k):
 for _ in range(5):
  p,y=z.T;t=np.arcsin(p)-y;u=k*np.sin(t)-p;z=np.stack((u,t-np.arcsin(u)),axis=-1)
 return z
def orb(z,k,q):
 a=[]
 for _ in range(q):a.append(z);z=G(z,k)
 return np.array(a)
def poly(x,c):return Polygon(np.asarray(x-c,float))
def barrier(n,p,a,b,m=257):
 k=np.longdouble('1.4975');q=n//5;A=orb(np.array([a,'0'],dtype=np.longdouble),k,q);B=orb(np.array([b,'0'],dtype=np.longdouble),k,q);ii=np.argsort((-p*np.arange(q))%q);A=A[ii];B=B[ii];cen=A.mean(0);B=np.roll(B,min(range(q),key=lambda j:np.sum((A-np.roll(B,j,axis=0))**2)),axis=0)
 vv=[]
 for s in [-1,0,1]:
  v=np.empty((2*q,2),dtype=A.dtype);v[::2]=A;v[1::2]=np.roll(B,s,axis=0);P=poly(v,cen)
  if P.is_valid:vv.append((P.length,v))
 v=min(vv,key=lambda z:z[0])[1];v1=np.roll(v,-1,axis=0)
 def make(anchors,m):
  e=np.zeros((2*q,m,2),dtype=v.dtype);t=np.linspace(0,1,m,dtype=v.dtype)[:,None]
  for a in anchors:
   w=v[a]+(v1[a]-v[a])*t;e[a]=w
   for sign in [1,-1]:
    x=w.copy();i=a
    for j in range(q//2 if sign==1 else (q-1)//2):
     x=G(x,k) if sign==1 else Gi(x,k);i=(i-2*p*sign)%(2*q);e[i]=x
  e[:,0]=v;e[:,-1]=v1;x=e[:,:-1].reshape(-1,2);D=poly(x,cen);E=poly(G(x,k),cen)
  if D.is_valid and E.is_valid:return D,E,x
 best=None
 for a in range(0,2*q,2*max(1,q//5)):
  for b in [a+1,(a-1)%(2*q)]:
   R=make([a,b],65)
   if R is not None:
    S=R[1].difference(R[0]).area
    if best is None or S<best[0]:best=(S,a,b)
 D,E,x=make(best[1:],m);out=E.difference(D);lobes=[out] if out.geom_type=='Polygon' else list(out.geoms);lobe=max(lobes,key=lambda p:p.area);c=np.array(lobe.centroid.coords[0])+cen;z=Gi(c,k);print('barrier',n,'anchors',best[1:],'flux',out.area,'largest',lobe.area,'bounds',lobe.bounds,'center',c,'initial',z,flush=True)
 return float(k),D,E,np.asarray(cen,float),np.asarray(z,float),np.asarray(c,float),out.area

def canonical(z):return np.array([z[0],np.arcsin(z[0])+z[1]])
def cart(z):return np.array([z[0],z[1]-np.arcsin(z[0])])
def localrun(z,k,h,N=4096,L=64,steps=5):
 # centered at exact classical trajectory, x and Fourier variable scaled by sqrt(h)
 sh=np.sqrt(h);dx=2*L/N;x=(np.arange(N)-N//2)*dx;v=2*np.pi*fftfreq(N,dx);rev=(-np.arange(N))%N
 ft=lambda w:fft(np.fft.ifftshift(w),norm='ortho');ift=lambda w:np.fft.fftshift(ifft(w,norm='ortho'))
 w=np.exp(-x*x/2).astype(complex);w/=np.linalg.norm(w);M=np.eye(2);nodes,weights=leggauss(8);nodes=(nodes+1)/2;weights=weights/2;edge=0;maxcoord=0
 for j in range(steps):
  P,t=z;w=w[rev];z=-z;P,t=z;dv=sh*v
  # sin(dv)-dv evaluated with series for small dv; all occupied modes are small
  rem=np.where(abs(dv)<.03,dv**3*(-1/6+dv**2*(1/120-dv**2/5040)),np.sin(dv)-dv)
  a=k*(np.cos(t)*2*np.sin(dv/2)**2+np.sin(t)*rem)/h
  w=ift(np.exp(1j*a)*ft(w));P=P-k*np.sin(t)
  # V_B residual via integral of second derivative; avoid subtracting large phases
  d=sh*x;arg=P+nodes[:,None]*d
  if np.max(abs(arg))>=1:raise ValueError('box outside chart')
  b=x*x*np.sum(weights[:,None]*(1-nodes[:,None])*2/np.sqrt(1-arg*arg),axis=0)
  w*=np.exp(1j*b);z=np.array([P,t+2*np.arcsin(P)])
  A=np.array([[-1,k*np.cos(t)],[0,-1]]);A[1]=2*A[0]/np.sqrt(1-P*P)+A[1];M=A@M
  edge=max(edge,np.sum(abs(w[abs(x)>.8*L])**2),np.sum(abs(ft(w)[abs(v)>.8*max(abs(v))])**2));maxcoord=max(maxcoord,np.sqrt(np.sum(x*x*abs(w)**2)),np.sqrt(np.sum(v*v*abs(ft(w))**2)))
 X=x*w;V=ift(v*ft(w));mean=np.array([np.vdot(w,X).real,np.vdot(w,V).real]);cov=np.array([[np.vdot(X,X).real,np.vdot(X,V).real],[np.vdot(X,V).real,np.vdot(V,V).real]])-np.outer(mean,mean)
 return z,x,v,w,ft,ift,M,mean,cov,edge,maxcoord

def tangent(D,cen,c,delta=1e-6):
 # nearest boundary segment, estimate tangent using local arclength secant
 b=D.exterior;u=Point(c-cen);s=b.project(u);pts=np.array([b.interpolate((s-delta)%b.length).coords[0],b.interpolate((s+delta)%b.length).coords[0]])+cen;mid=np.array(b.interpolate(s).coords[0])+cen
 d=canonical(pts[1])-canonical(pts[0]);n=np.array([-d[1],d[0]])/np.linalg.norm(d)
 if np.dot(n,canonical(c)-canonical(mid))<0:n=-n
 return canonical(mid),n

def prob(z,x,v,w,ft,h,mid,n):
 # sign of linear observable nP*deltaP+nt*deltat plus offset; exact quadrature via chirp
 a,b=n;shift=np.dot(n,z-mid)/np.sqrt(h)
 if abs(b)<1e-10:return np.sum(abs(w[(a*x+shift)>0])**2)
 q=ft(w*np.exp(1j*a*x*x/(2*b)));val=b*v+shift
 # integrate step using fractional boundary bin, reducing lattice error
 dv=abs(b)*(v[1]-v[0]);return np.sum(abs(q)**2*np.clip(.5+val/dv,0,1))
if __name__=='__main__':
 import sys
 for n,p,a,b in DATA:
  if len(sys.argv)>1 and n not in list(map(int,sys.argv[1:])):continue
  k,D,E,cen,z,c,phi=barrier(n,p,a,b);z=canonical(z);c=canonical(c);mid,normal=tangent(D,cen,cart(c),delta=1e-6)
  print('tangent',mid,normal,'distance',np.dot(normal,c-mid),flush=True)
  for r in [.1,.3,1,3,10]:
   h=r*phi/(2*np.pi)
   for N,L in [(4096,64),(8192,96)]:
    zz,x,v,w,ft,ift,M,mu,C,edge,mx=localrun(z,k,h,N,L);pout=prob(zz,x,v,w,ft,h,mid,normal);cl=ndtr(np.dot(normal,zz-mid)/np.sqrt(h*(normal@M@M.T@normal)/2));print('run',n,r,N,L,'h',h,'errcenter',np.linalg.norm(zz-c),'norm',np.linalg.norm(w),'edge',edge,'maxcoord',mx,'mean',mu,'covrel',np.linalg.norm(C-M@M.T/2)/np.linalg.norm(M@M.T/2),'prob',pout,'linclass',cl,flush=True)
 print(np.__version__,scipy.__version__,shapely.__version__)
