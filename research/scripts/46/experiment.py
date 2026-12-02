import numpy as np
import scipy
from scipy.linalg import eigh,eig
from scipy.special import gammaln
from scipy.optimize import linear_sum_assignment
from math import comb,factorial,log,exp

def matrices(N,M):
 F=np.zeros((M,N,N)); fact=[factorial(j) for j in range(N+M)]; logs=gammaln(np.arange(N)+1.)
 for m in range(M): F[m,m,m]=1
 for s in range(1,(N-1)//2+1):
  for n in range(N-2*s):
   terms=[]
   for j in range(M):
    a=j-s; coeff=comb(n-a-1,n) if a<0 else ((-1)**n*comb(a,n) if n<=a else 0)
    terms.append((-1)**j*(fact[s+j]//fact[j])*coeff)
   for m in range(M):
    integer=sum(comb(m,j)*terms[j] for j in range(m+1))
    z=0. if not integer else (-1)**s*(1 if integer>0 else -1)*exp((logs[n]-logs[n+2*s])/2+log(abs(integer)))
    F[m,n,n+2*s]=F[m,n+2*s,n]=z
 return F
A=np.array([8/15,8/25,613407/3932500,856/16875,969459176133419169019253/419230796432307932337890625,0,-864539458447392290978755542782519/56976483696884960621832168750000000])
B=np.array([-2/3,3/5,-1871807/3146000,52507673/84942000,-1239657658983127078968227/1839824295200071383060000,210930131232421572618821873/272476457603184125491200000,-2775994132156676232321313129997239/3500635158336611980605368448000000])
theta=np.arccos(.6); angle=np.arctan(.5)
def bases(N,b):
 eps=np.sqrt(b*55/7); p=np.diag(np.sqrt(np.arange(1,N+9)/2),1);p=p+p.T
 L=np.zeros_like(p);R=L.copy(); P=p@p
 for r,(a,c) in enumerate(zip(A,B),1):
  P=P@p; L+=c*eps**r*2**((r+2)/2)*P;R+=a*eps**r*2.5**((r+2)/2)*P
 return L[:N,:N],R[:N,:N]
def calc(F,L,R,c,b,ref=None,jac=False):
 M,N,_=F.shape; l=len(c); n=np.arange(N);D=np.exp(-1j*theta*(n+.5)); rot=np.exp(-1j*angle*n)
 LL=L+np.einsum('m,mij->ij',c[:M],F);RR=R.copy()
 if l==2*M: RR+=np.einsum('m,mij->ij',c[M:],F)
 lv,V=eigh(LL);rv,W0=eigh(RR); W=rot.conj()[:,None]*W0
 U=(V*np.exp(1j*lv))@V.T@(D[:,None]*W*np.exp(1j*rv))@W.conj().T
 ev,vec=eig(U); target=D[:M]*np.exp(-1j*b*np.arange(M)*(np.arange(M)+1));
 if ref is None: ref=np.eye(N)[:,:M]
 row,col=linear_sum_assignment(-abs(ref.conj().T@vec)**2);vec=vec[:,col];ev=ev[col]
 eps=np.sqrt(b*55/7); common=-b/4-101/660*eps**2+1462742054035037/24103923386400000*eps**6
 target*=np.exp(1j*common)
 err=np.angle(ev/target)
 if not jac:return err,vec,ev,U
 dl=lv[:,None]-lv[None,:];dr=rv[:,None]-rv[None,:]; Kl=np.exp(.5j*dl)*np.sinc(dl/(2*np.pi));Kr=np.exp(-.5j*dr)*np.sinc(dr/(2*np.pi))
 X=V.T@vec;Y=W.conj().T@vec
 J=[np.einsum('ik,ij,jk->k',X.conj(),Kl*(V.T@f@V),X).real for f in F]
 if l==2*M:J += [np.einsum('ik,ij,jk->k',Y.conj(),Kr*(W0.T@f@W0),Y).real for f in F]
 return err,vec,ev,U,np.array(J).T

def fit(F,L,R,b,dual,ref=None):
 M,N,_=F.shape;c=np.zeros(M*(1+dual))
 for it in range(8):
  err,vec,ev,U,J=calc(F,L,R,c,b,ref,True); e=max(abs(err));print('iter',it,e,'cond',np.linalg.cond(J),flush=True)
  if e<1e-12:return c,vec,ev
  dc=np.linalg.lstsq(J,-err,rcond=None)[0]
  for j in range(10):
   cc=c+dc*2.**-j; er,vv,_,_=calc(F,L,R,cc,b,vec)
   if max(abs(er))<e:c=cc;ref=vv;break
  else:raise RuntimeError('line search')
 raise RuntimeError('iteration limit')

def track(F,b,steps=32):
 M,N,_=F.shape;ref=np.eye(N)[:,:M]
 for frac in np.linspace(0,1,steps+1)[1:]:
  L,R=bases(N,b*frac**2)
  er,v,ev,U=calc(F,L,R,np.zeros(M),b*frac**2,ref)
  ov=np.min(abs(np.sum(ref.conj()*v,axis=0))**2)
  if ov<.85: print('track low overlap',frac,ov,flush=True)
  ref=v
 return ref

def main():
 Nmax=384;F=matrices(Nmax,16)
 for b in (1e-5,1e-4,1e-3):
  L,R=bases(Nmax,b)
  N=128;M=16;ff=F[:M,:N,:N]
  ref=track(ff,b,64)
  print('tracked',b, 'initial max',max(abs(calc(ff,L[:N,:N],R[:N,:N],np.zeros(M),b,ref)[0])),flush=True)
  for dual in (False,True):
   print('case',b,M,dual,flush=True)
   try:c,vec,ev=fit(ff,L[:N,:N],R[:N,:N],b,dual,ref)
   except RuntimeError as ex:print(ex,flush=True);continue
   print('cnorm',np.linalg.norm(c),flush=True)
   for N2 in (192,384):
    ff2=F[:M,:N2,:N2];pad=np.pad(vec,((0,N2-N),(0,0)));err,vv,ee,U=calc(ff2,L[:N2,:N2],R[:N2,:N2],c,b,pad)
    print('validate',N2,max(abs(err)),max(np.linalg.norm(U@pad-pad*ev,axis=0)),np.min(abs(np.sum(pad.conj()*vv,axis=0))**2),flush=True)
   np.savez('fit_'+str(b)+'_'+str(M)+'_'+str(dual)+'.npz',c=c,vec=vec,ev=ev)
 print(np.__version__,scipy.__version__)
if __name__=='__main__':main()
