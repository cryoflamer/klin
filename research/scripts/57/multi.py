from opt import *
from scipy.optimize import least_squares

def report(N,h,d):
 a,b=solve(N,h,d);return np.dot(a,a)+np.dot(b,b),np.sqrt(np.sum(a[21:]**2+b[21:]**2)),max(abs(a[-1]),abs(b[-1]))
N=40;h=.08
sc=np.array([.003,.12,.53,2.,8.])*h**np.arange(1,6)
base=report(N,h,np.zeros(5))[0]
def resid(x):
 a,b=solve(N,h,x*sc);return np.r_[a[1:],b[1:]]/np.sqrt(base)
for x0 in [np.array([0.,0.,1.,0.,0.]),np.array([0.,1.,0.,0.,0.])]:
 fit=least_squares(resid,x0,max_nfev=35,ftol=1e-11,gtol=1e-9,xtol=1e-10,diff_step=1e-5)
 d=fit.x*sc; print('fit',fit.status,fit.nfev,fit.optimality,fit.x*sc/h**np.arange(1,6),np.sum(fit.fun**2),flush=True)
 for M in [40,45,50,60]:print('val',M,report(M,h,d),report(M,h,np.zeros(5)),flush=True)
