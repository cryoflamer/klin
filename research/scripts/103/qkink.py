import numpy as np
import scipy
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
rho=.37; c=1.4; J=2*rho*c
# phi=-omega*t+kappa*x; S positive for negative phase rotation.
def measure(O0,r,v):
    O=r*O0; lam=np.sqrt(O0**2-O**2)/c; g=1/np.sqrt(1-(v/c)**2); w=g*O; k=g*O*v/c**2
    def dens(z):
        sech=2*np.exp(-abs(z))/(1+np.exp(-2*abs(z))); s2=sech**2
        tx=lam*g*sech; tt=-v*tx
        return np.array([rho/2*(tt**2+c*c*tx**2+s2*(w*w+c*c*k*k+O0*O0)),rho*(-tt*tx+s2*w*k),rho*w*s2,lam*g*s2/2])/(lam*g)
    E,P,S,N=[quad(lambda z:dens(z)[i],-np.inf,np.inf,epsabs=2e-12,epsrel=2e-12)[0] for i in range(4)]
    E0=O0*np.hypot(J,S); h=J/(r*np.sqrt(1-r*r))
    # Euler-Lagrange residual of theta, phi smooth at every finite z.
    z=np.linspace(-8,8,201); sn=1/np.cosh(z); cs=-np.tanh(z); txx=(lam*g)**2*sn*cs; ttt=v*v*txx
    eq=ttt-c*c*txx-sn*cs*(w*w-c*c*k*k-O0*O0)
    # phase equation div(sin^2(theta) grad(phi))=0
    dx=2*sn*sn*cs*lam*g; dt=-v*dx
    eqp=-w*dt-c*c*k*dx
    err=max(abs(E-g*E0),abs(P-g*E0*v/c**2),abs(N-1),abs(S-J*r/np.sqrt(1-r*r)),abs(E/w-h),np.max(abs(eq)),np.max(abs(eqp)))
    if v!=0:err=max(err,abs(P/k-h))
    return E,P,S,N,E/w,err
print('versions',np.__version__,scipy.__version__,'rho,c,J,hmin',rho,c,J,2*J)
errors=[]
for O0 in [.4,1.,2.5,5.]:
    for r in [.1,.3,.5,1/np.sqrt(2),.85,.95]:
        for v in [-.8*c,0.,.6*c]:
            E,P,S,N,h,e=measure(O0,r,v);errors.append(e)
            if v==0:print('rest',O0,r,'E',E,'S',S,'h',h,'N',N)
    res=minimize_scalar(lambda r:measure(O0,r,0.)[4],bounds=(.05,.99),method='bounded',options={'xatol':1e-12});print('minimum',O0,res.x,res.fun)
print('max residual',max(errors),'cases',len(errors))
# Energy control at fixed S: replace optimal inverse width by arbitrary width b;
# frequency readjusted to conserve S, phase spatially uniform.
for S in [.2*J,J,3*J]:
    O0=2.5; b0=O0/c/np.sqrt(1+(S/J)**2); E0=O0*np.hypot(J,S)
    for ratio in [.5,.8,1.,1.2,2.]:
        b=ratio*b0; O=S*b/(2*rho); E=rho*(c*c*b+O0*O0/b)+S*S*b/(4*rho)
        print('width',S/J,ratio,'excess',E-E0)
