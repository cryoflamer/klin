from opt import *
from scipy.optimize import brentq

def curvature(h,step=.001,N=40):
 d=np.zeros(5);a0,b0=solve(N,h,d);d[2]=h**3*step;a,b=solve(N,h,d);s=a+b;s0=a0+b0
 return (.5*np.dot(s-s0,s+s0)+.5*np.dot(a-b,a-b))/d[2]**2
for step in [.001,.005,.01]:
 print('step',step, 'curv',curvature(.06,step),curvature(.08,step),'threshold',brentq(lambda h:curvature(h,step),.06,.08,xtol=1e-10),flush=True)
for N in [40,45,50,60]:
 a,b=solve(N,.08,np.zeros(5));d=np.zeros(5);d[2]=.08**3*.5291421683441748;x,y=solve(N,.08,d);print('holdout',N,np.dot(x,x)+np.dot(y,y),np.dot(a,a)+np.dot(b,b),flush=True)
