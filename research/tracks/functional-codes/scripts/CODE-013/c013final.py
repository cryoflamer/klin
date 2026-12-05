import numpy as np
from code013 import orbit,step,kl,k,f,phy
from c013area import trace
from scipy.optimize import brentq
# Root evaluation without physical audit; full curve audit follows.
for n,j,ta,tb in [(17,471,-2.168185948264671e-08,-1.7508223048026694e-08),(305,6934,-2.0389470539232856e-09,-1.6694691018111828e-09)]:
 arr,mu,v=orbit(n)
 for extra in [0,2]:
  J=j+extra*n;factor=mu**extra
  def fun(t):
   x,y=np.longdouble(t)*v
   for i in range(J):x,y=step(x,y,i,arr)
   q,p=arr[J%n]+[x,y];return float(p-kl*f(q)/2)
  ts=[brentq(fun,float(t/factor*1.0005),float(t/factor*.9995),xtol=1e-29,rtol=1e-15) for t in [ta,tb]]
  for N in [257,513]:
   t=np.linspace(*ts,N,dtype=np.longdouble);q,p,g,D,m,u,w=trace(t,J,arr,v,1);h=(t[-1]-t[0])/(N-1);integrand=2*g*u;area=h/3*(integrand[0]+integrand[-1]+4*np.sum(integrand[1:-1:2])+2*np.sum(integrand[2:-1:2]));dist=[min(np.linalg.norm(arr-np.array([q[i],p[i]]),axis=1)) for i in [0,-1]]
   assert min(m)>0 and min(abs(D[[0,-1]]))>.01 and min(dist)>1e-7 and max(abs(g[[0,-1]]))<1e-14
   print('RESULT',n,extra,N,'area',float(area),'margin',float(min(m)),'det',float(D[0]),float(D[-1]),'dist',list(map(float,dist)),'changes',int(np.sum(g[1:-2]*g[2:-1]<0)),'ends',float(q[0]),float(p[0]),float(q[-1]),float(p[-1]),'g',float(g[0]),float(g[-1]),flush=True)
