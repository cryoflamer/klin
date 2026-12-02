from scan import *
from scipy.optimize import brentq

def solve(z,k,n,kind):
 def fun(x):
  w,J=it(x,k,n,kind);return w-x,J-np.eye(2)
 a=root(fun,z,jac=True,tol=1e-10);w,J=it(a.x,k,n,kind)
 if not np.isfinite(w).all() or np.linalg.norm(w-a.x)>2e-11:return None,None
 return a.x,J

def flip(z,lo,hi,n,kind):
 def fn(k):
  zz,J=solve(z,k,n,kind)
  if zz is None:raise ValueError('root')
  return np.trace(J)+2
 k=brentq(fn,lo,hi,xtol=5e-15);z,J=solve(z,k,n,kind);return k,z,J

def cascade(kind,k,n,z,span,levels=5):
 z,J=solve(np.array(z),k,n,kind)
 lo=k;zz=z.copy();hi=k+span
 k,z,J=flip(z,lo,hi,n,kind);ks=[k];records=[]
 for level in range(levels):
  print('flip',kind,n,format(k,'.15f'),z,'trace',np.trace(J),'res',np.linalg.norm(it(z,k,n,kind)[0]-z),flush=True)
  records.append((n,k,z.copy()))
  if level==levels-1:break
  # next interval estimate (first measured by scanning)
  gap=span*4 if level==0 else (ks[-1]-ks[-2])/8.7
  # try newborn orbit at 15% of guessed gap
  dk=gap*.15;kk=k+dk;parent,M=solve(z,kk,n,kind)
  _,V=np.linalg.eig(J);idx=np.argmin(abs(np.linalg.eigvals(J)+1));v=V[:,idx].real;v/=np.linalg.norm(v)
  child=None
  for fac in [.02,.05,.1,.2,.5,1,2,4,8,16,32]:
   for sign in [-1,1]:
    a,B=solve(parent+sign*fac*np.sqrt(dk)*v,kk,n*2,kind)
    if a is None:continue
    w,_=it(a,kk,n,kind);tr=np.trace(B)
    if np.linalg.norm(w-a)>1e-7 and -2<tr<2:child=a;break
   if child is not None:break
  if child is None:print('child fail',gap,dk);break
  print('child',kk,child,'trace',np.trace(B),flush=True)
  n*=2;prev=kk;zz=child;found=False
  for j in range(1,801):
   nk=kk+gap*.005*j;a,B=solve(zz,nk,n,kind)
   if a is None or np.linalg.norm(a-zz)>.01 or np.linalg.norm(it(a,nk,n//2,kind)[0]-a)<1e-7:print('track fail',nk);break
   if np.trace(B)<-2:
    try:k,z,J=flip(zz,prev,nk,n,kind);found=True
    except Exception as ex: print(ex)
    break
   prev=nk;zz=a
  if not found:break
  ks.append(k)
  if len(ks)>2:print('ratio',(ks[-2]-ks[-3])/(ks[-1]-ks[-2]),flush=True)
 return records
if __name__=='__main__':
 for args in [(0,.9035,7,[-.457070509,0],.0005),(1,1.5,5,[.74769169,-.64774006],.0005)]:cascade(*args)
