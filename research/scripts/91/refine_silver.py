from silver_curve import *
from scipy.optimize import minimize_scalar
def check(Z,k):
 N=len(Z);m=np.fft.fftfreq(N)*N;coef=np.fft.fft(Z,axis=0)/N
 def interp(t):return (np.exp(2j*np.pi*t*m)@coef).real
 c=(1-np.sqrt(1+4*k))/2;alpha=np.arccos(c)/2;sa,ca=np.sin(alpha),np.cos(alpha);ds=2/(2-c)
 def height(z):p,Y=z;return 1-ds/2*(1+2*p+(Y*np.tan(alpha))**2)
 ts=np.arange(2048)/2048; hs=np.array([height(interp(t)) for t in ts]);i=hs.argmin();r=minimize_scalar(lambda t:height(interp(t)),bounds=((i-1)/2048,(i+1)/2048),method='bounded',options={'xatol':1e-14});t=r.x
 tangent=np.fft.ifft((2j*np.pi*m)[:,None]*np.fft.fft(Z,axis=0),axis=0).real;S=abs(np.mean(Z[:,0]*tangent[:,1]));pts=np.array([interp(t) for t in ts]);W,*_=mapv(pts,k);p,Y=pts.T;d=ds*(1+2*p);tau=-np.sqrt(d*ds)*Y*np.tan(alpha);h=1-(d*d+tau*tau)/(2*d);vt=tau/np.sqrt(d);vx=vt*ca-np.sqrt(d)*sa;vy=vt*sa+np.sqrt(d)*ca;T1=2*np.sqrt(d)/ca;b=sa*vx+ca*vy;T2=(b+np.sqrt(np.maximum(0,b*b+4*ca*ca*h)))/ca;normal=sa*vx+ca*(vy-T2);tang=-ca*vx+sa*(vy-T2);d2=normal**2;tau2=tang*np.sqrt(d2);actual=np.stack(((d2/ds-1)/2,-tau2/(np.tan(alpha)*np.sqrt(d2*ds))),axis=1);valid=(h>0)&(T2>0)&(T2<T1)&(vx<0);err=np.max(abs(actual[valid]-W[valid])) if valid.any() else np.nan
 print('refine',k,N,'S',S,'min_y',r.fun,'phase',t,'alpha',np.degrees(alpha),'minT1-T2',min(T1-T2),'maxvx',max(vx),'valid',valid.mean(),'ray_error',err,flush=True)
 return r.fun
if __name__=='__main__':
 z=curve(.14,65);z=curve(.14,129,z)
 for k in [.1395,.139,.138,.137]:z=curve(k,129,z)
 check(z,.137)
 for k in [.1366,.13655,.13652,.1365]:
  z=curve(k,129,z);check(z,k)
 z0=z.copy()
 def fun(k):return check(curve(k,129,z0),k)
 k=brentq(fun,.1365,.1366,xtol=5e-13);z=curve(k,257,z0);check(z,k);print('ROOT',k,flush=True)
