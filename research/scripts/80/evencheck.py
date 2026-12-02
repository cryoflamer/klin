import even as e
from curve import *
from scipy.optimize import brentq
for n,p,seed,ps in [(720,55,'1.508756721938388961376312','-.9045703083217199442008272'),(3050,233,'1.50875466878987410555785','-.9045707575112085160005113')]:
 k=1.49746;parent,J=solve(np.array([.74769411,-.64774621]),k,5,1);C=chart(J)
 for kind,x in [(1,seed),(2,ps)]:
  z,_=e.initial(e.mp.mpf(x),kind);o=orbit(np.array(z,dtype=float).ravel(),k,n,1);ix=np.argmin(np.linalg.norm(o[:5]-parent,axis=1));vv=(o[ix::5]-parent)@C.T;th=np.arctan2(vv[:,1],vv[:,0]);wind=np.sum(np.angle(np.exp(1j*(np.roll(th,-1)-th))))/(2*np.pi);print('wind',n,kind,wind,flush=True)
 def fun(k):
  e.k=e.mp.mpf(str(k));e.p.k=e.k
  r=e.solve(e.mp.mpf(seed),n,1);return float(r[2]-e.mp.mpf('.25'))
 try:
  kr=brentq(fun,1.497455,1.497465,xtol=1e-14);print('threshold',n,format(kr,'.15f'),fun(kr),flush=True)
 except Exception as ex:print('threshold fail',n,ex,flush=True)
 e.k=e.mp.mpf('1.49746');e.p.k=e.k
