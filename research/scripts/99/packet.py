import numpy as np
import os
m=1.7; D=.23; a=1.; L=float(os.getenv("BOX", "100")); N=round(L*20.48); ds=L/N
s=(np.arange(N)-N//2)*ds; k=2*np.pi*np.fft.fftfreq(N,ds)
def pot(x):
 y=(s-x+L/2)%L-L/2; z=np.cosh(y/a)**-2
 return -2*D/a**2*z,4*D/a**3*z*np.tanh(y/a)
def obs(x,P,w,S):
 rho=abs(w)**2; wh=np.fft.fft(w); K=ds/N*np.sum(k*abs(wh)**2); X=ds*np.dot(s,rho)/S; V,_=pot(x); H=P*P/(2*m)+D*ds/N*np.sum(k*k*abs(wh)**2)+ds*np.dot(V,rho)
 return np.array([x,P,K/S,X,H,P+K,ds*rho.sum()])
def run(v,S,offset,dp,dt,T):
 x=0.; P=m*v+dp; w=np.sqrt(S/(2*a))/np.cosh((s-offset)/a)*np.exp(1j*v*s/(2*D)); free=np.exp(-1j*D*k*k*dt); rows=[obs(x,P,w,S)]; h=dt/2
 for j in range(round(T/dt)):
  V,Vp=pot(x); P+=h*ds*np.dot(Vp,abs(w)**2);w*=np.exp(-1j*h*V)
  x+=dt*P/m; w=np.fft.ifft(free*np.fft.fft(w))
  V,Vp=pot(x); P+=h*ds*np.dot(Vp,abs(w)**2);w*=np.exp(-1j*h*V)
  rows.append(obs(x,P,w,S))
 z=np.array(rows); mean=np.trapezoid(z[:,1:3],dx=dt,axis=0)/T; r=z[:,0]-z[:,3]; drift=np.max(abs(z[:,4:]-z[0,4:]),axis=0); balance=(mean[0]-2*m*D*mean[1])-m*(r[-1]-r[0])/T
 print(f'v={v} S={S} offset={offset} dp={dp} dt={dt} T={T}', 'P/k mean',mean[0]/mean[1], 'relative max',max(abs(r)), 'velocity error',max(abs(z[:,1]-2*m*D*z[:,2])), 'H,Q,S drift',drift,'identity defect',balance, 'energy',z[0,4], flush=True)
 if offset==0 and dp==0:
  exact=np.sqrt(S/(2*a))/np.cosh((s-v*T)/a)*np.exp(1j*(v*s/(2*D)-(v*v/(4*D)-D/a**2)*T));print('exact wave L2',np.sqrt(ds*np.sum(abs(w-exact)**2)),'x err',abs(x-v*T),flush=True)
 return z
if __name__=='__main__':
 print('numpy',np.__version__)
 for v,S in [(.2,.3),(.6,1.),(1.2,2.5),(-.45,1.4)]:run(v,S,0,0,.01,10.)
 for dt in [.02,.01,.005]:run(.6,1.,.15,.05,dt,20.)
