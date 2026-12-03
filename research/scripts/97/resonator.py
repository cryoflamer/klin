import numpy as np
from scipy.optimize import brentq
# R=c=1, reference omega0=kappa0; all parameters fixed across frequency scan.
R=1.; c=1.; k=1.; omega0=20.; gamma=1.; kap0=omega0/c

def H(u,side):
    if side=='flat':return -k*R*np.arcsin(u)**2/2
    # Integral 2R(asin(u)-u), stable for small u
    u=np.asarray(u);return R*np.where(abs(u)<.03,u**4/12+u**6/40+5*u**8/448,2*(u*np.arcsin(u)+np.sqrt(1-u*u)-1)-u*u)

def ell(u,side):
    if side=='flat':return -k*R*np.arcsin(u)/np.sqrt(1-u*u)
    return 2*R*(np.arcsin(u)-u)

def band(K,side):
    a=kap0*H(K/kap0,side)/2
    return omega0+gamma*np.tan(a), gamma/2*ell(K/kap0,side)/np.cos(a)**2

def scattering(omega,u,side):
    K=omega/c*u; w,v=band(K,side); d=omega-w
    r=(d-1j*gamma)/(d+1j*gamma); tau=2*gamma/(d*d+gamma*gamma)
    return r,tau*v,tau

def main():
    u=np.linspace(-.15,.15,601)
    print('numpy',np.__version__)
    for w in [18.,19.,19.9,20.,20.05,20.1,21.,22.]:
        a=w/omega0;d=(w-omega0)/gamma
        out=[]
        for side in ['flat','arc']:
            r,e,tau=scattering(w,u,side); tar=ell(u,side);err=np.linalg.norm(e-tar)/np.linalg.norm(tar)
            out.append((err,np.max(abs(abs(r)-1)),tau.min(),tau.max()))
        print('frequency',w,'linear/cubic ratios',a/(1+d*d),a**3/(1+d*d),'metrics',out)
    for side in ['flat','arc']:
        K=kap0*u;w,v=band(K,side);r,e,tau=scattering(omega0,u,side)
        du=1e-6;rp=scattering(omega0,u+du,side)[0];rm=scattering(omega0,u-du,side)[0];num=-np.angle(rp*np.conj(rm))/(2*du*kap0)
        target=-np.exp(-1j*kap0*H(u,side));print('exact',side,'phase',max(abs(r-target)),'shift',max(abs(e-ell(u,side))),'finite difference',max(abs(num-e)),'band',w.min(),w.max())
    # Time-domain positive-frequency envelope single-port equation a_dot=(-i wb-gamma)a+sqrt(2gamma)s_in.
    # Unit power monochromatic drive in rotating frame; a(t)=a_ss(1-exp(-(gamma-i Delta)t)).
    # s_out=s_in-sqrt(2gamma)a; exact instantaneous energy balance.
    t=np.linspace(0,12,1201)
    for omega in [19.,20.,21.]:
        wb,_=band(0.1*omega,'flat');d=omega-wb
        a=np.sqrt(2*gamma)/(gamma-1j*d)*(1-np.exp((-gamma+1j*d)*t));adot=(-gamma+1j*d)*a+np.sqrt(2*gamma);out=1-np.sqrt(2*gamma)*a
        print('time',omega,'balance',max(abs(2*np.real(np.conj(a)*adot)-(1-abs(out)**2))),'steady output',abs(out[-1]),'stored energy',abs(a[-1])**2)
    # two conditions: matching linear coefficient of flat and cubic of arc. Both positive omega, common gamma.
    w2=omega0+gamma**2/omega0
    print('flat-only extra root',w2,'arc ratio', (w2/omega0)**2)
    # Frequency sweeps: no forced selection in all-pass scattering; local fixed band does not impose incident omega.
if __name__=='__main__':main()
