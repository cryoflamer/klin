from opt import *
from scipy.optimize import least_squares

def jdiff(a,b,a0,b0):
 s=a+b;s0=a0+b0
 return .5*np.dot(s-s0,s+s0)+.5*np.dot(a-b,a-b)

def scan(N,h,K=5):
 a0,b0=solve(N,h,np.zeros(K));base=np.dot(a0,a0)+np.dot(b0,b0)
 print('N,h,base,last',N,h,base,a0[-1],flush=True)
 for k in range(K):
  d=np.zeros(K);d[k]=max(h**(k+1)*.01, 1e-11);a,b=solve(N,h,d)
  print(k+1, 'step',d[k], 'curvature',jdiff(a,b,a0,b0)/d[k]**2,flush=True)
for h in [.04,.06,.08,.1,.12]:scan(40,h)
