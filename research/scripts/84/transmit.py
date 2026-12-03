import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'83'))
from local import *
from shape import quadpoly
from scipy.linalg import eigh,svdvals
from numpy.polynomial.polynomial import polyval,polyint

def frame(points,w,h,n):
 x,y=points.T/np.sqrt(h); s=np.sqrt(np.average(y*y,weights=w)); V=np.vander(y/s,4,increasing=True); c=np.linalg.lstsq(V*np.sqrt(w[:,None]),x*np.sqrt(w),rcond=None)[0]/s**np.arange(4); xp=x-polyval(y,c); l=(np.average(y*y,weights=w)/np.average(xp*xp,weights=w))**.25
 a=(y/l-1j*l*xp)/np.sqrt(2); A=np.zeros((n,n),complex)
 for j in range(0,len(w),2048):
  aa=a[j:j+2048]; Z=np.empty((n,len(aa)),complex); Z[0]=np.exp(-abs(aa)**2/2)*np.sqrt(w[j:j+2048]/(2*np.pi*h))
  for m in range(1,n): Z[m]=Z[m-1]*aa/np.sqrt(m)
  A+=Z@Z.conj().T
 return A,c,l

def basis(v,c,l,n):
 q=v/l; B=np.empty((len(v),n),complex); B[:,0]=np.exp(-q*q/2)/np.pi**.25/np.sqrt(l)*np.sqrt(abs(v[1]-v[0])); B[:,1]=np.sqrt(2)*q*B[:,0]
 for j in range(2,n): B[:,j]=np.sqrt(2/j)*q*B[:,j-1]-np.sqrt((j-1)/j)*B[:,j-2]
 return B*np.exp(-1j*polyval(v,polyint(c)))[:,None]

def grid(N,L):
 x=(np.arange(N)-N//2)*(2*L/N); v=2*np.pi*fftfreq(N,2*L/N)
 ft=lambda w:fft(np.fft.ifftshift(w,axes=0),axis=0,norm='ortho'); it=lambda w:np.fft.fftshift(ifft(w,axis=0,norm='ortho'),axes=0)
 return x,v,ft,it

def propagate(z,k,h,x,v,ft,it,W,linear=False):
 sh=np.sqrt(h); rev=(-np.arange(len(x)))%len(x); nodes,weights=leggauss(8); nodes=(nodes+1)/2; weights/=2
 def tail(w):return max(np.sum(abs(w[abs(x)>.85*max(x)])**2,axis=0).max(),np.sum(abs(ft(w)[abs(v)>.85*max(v)])**2,axis=0).max())
 edge=tail(W)
 for _ in range(5):
  W=W[rev];P,t=-z;dv=sh*v;rem=np.where(abs(dv)<.03,dv**3*(-1/6+dv**2*(1/120-dv**2/5040)),np.sin(dv)-dv)
  a=k*np.cos(t)*v*v/2 if linear else k*(np.cos(t)*2*np.sin(dv/2)**2+np.sin(t)*rem)/h
  W=it(np.exp(1j*a)[:,None]*ft(W));edge=max(edge,tail(W));P-=k*np.sin(t);arg=P+nodes[:,None]*sh*x
  if np.max(abs(arg))>=1:raise ValueError('chart')
  b=x*x/np.sqrt(1-P*P) if linear else x*x*np.sum(weights[:,None]*(1-nodes[:,None])*2/np.sqrt(1-arg*arg),axis=0)
  W*=np.exp(1j*b)[:,None];z=np.array([P,t+2*np.arcsin(P)]);edge=max(edge,tail(W))
 return z,W,edge

def run(args,N,L,nf,order):
 k,D,E,cen,z,c,phi=barrier(*args,m=513);out=E.difference(D);P=max(list(out.geoms) if out.geom_type!='Polygon' else [out],key=lambda p:p.area);pts,w=quadpoly(P,order);pts+=cen;src=Gi(pts,k);ci=canonical(z);co=canonical(c);src=np.array([src[:,0],np.arcsin(src[:,0])+src[:,1]]).T-ci;dst=np.array([pts[:,0],np.arcsin(pts[:,0])+pts[:,1]]).T-co;x,v,ft,it=grid(N,L)
 print('geometry',args[0],phi,w.sum(),N,L,nf,order,flush=True)
 for r in (list(map(float,sys.argv[6:])) if len(sys.argv)>6 else [.3,1,3,10]):
  h=r*phi/(2*np.pi);ai,bi,li=frame(src,w,h,nf);ao,bo,lo=frame(dst,w,h,nf);ei,Vi=eigh(ai);eo,Vo=eigh(ao);si=ei>1e-10;so=eo>1e-10;ei=ei[si];eo=eo[so];Vi=Vi[:,si];Vo=Vo[:,so];I=it(basis(v,bi,li,nf)@Vi);O=it(basis(v,bo,lo,nf)@Vo);gram=max(np.max(abs(I.conj().T@I-np.eye(len(ei)))),np.max(abs(O.conj().T@O-np.eye(len(eo)))))
  zz,W,edge=propagate(ci,k,h,x,v,ft,it,I);_,WL,edgeL=propagate(ci,k,h,x,v,ft,it,I,True);C=O.conj().T@W;CL=O.conj().T@WL;T=np.sqrt(eo[:,None])*C*np.sqrt(ei);TL=np.sqrt(eo[:,None])*CL*np.sqrt(ei);s=svdvals(T)**2;sl=svdvals(TL)**2;m=min(len(ei),len(eo));ideal=np.dot(ei[-m:],eo[-m:]);print('result',args[0],r,'h',h,'rank',len(ei),len(eo),'width',li,lo,'gram',gram,'edge',edge,edgeL,'closure',np.linalg.norm(zz-co),'trace',ei.sum(),eo.sum(),'max',ei[-1],eo[-1],'trans',s[:3],'sum',s.sum(),'ideal',ideal,'conditional',s.sum()/ei.sum(),'linear',sl[0],sl.sum(),'diff',np.linalg.norm(T-TL),flush=True)
if __name__=='__main__':
 n=int(sys.argv[1]);N=int(sys.argv[2]);L=float(sys.argv[3]);nf=int(sys.argv[4]);order=int(sys.argv[5]);run(next(a for a in DATA if a[0]==n),N,L,nf,order)
