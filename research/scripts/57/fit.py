from opt import *
from scipy.optimize import minimize_scalar

def report(N,h,d):
 a,b=solve(N,h,d);return np.dot(a,a)+np.dot(b,b),np.sqrt(np.sum(a[21:]**2+b[21:]**2)),max(abs(a[-1]),abs(b[-1]))
N=40;h=.08
base=report(N,h,np.zeros(5))[0]
print('base',base,flush=True)
for k in [2,3,4,5]:
 def obj(x):
  d=np.zeros(5);d[k-1]=h**k*x;return report(N,h,d)[0]/base
 xs=np.r_[0,np.geomspace(.0001,2,16)];ys=np.array([obj(x) for x in xs]);i=np.argmin(ys);print('scan',k,xs[i],ys[i],flush=True)
 if i>0 and i<len(xs)-1:
  fit=minimize_scalar(obj,bounds=(xs[i-1],xs[i+1]),method='bounded',options={'xatol':1e-9});print('fit',k,fit.x,fit.fun,flush=True)
  d=np.zeros(5);d[k-1]=h**k*fit.x
  for M in [40,50,60]: print('val',k,M,report(M,h,d),report(M,h,np.zeros(5)),flush=True)
