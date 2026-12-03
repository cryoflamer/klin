import numpy as np
import scipy
from scipy.integrate import solve_ivp
m,I,E,R=1.7,.8,1.3,1.
P0,J0=np.sqrt(m*E),np.sqrt(I*E); L=J0/P0; C=1.

def laws(kind,k,side,u):
 q=-np.arcsin(u)
 if kind=='id':
  A=k*q; VA=k*q*q/2; B=-2*u; VB=u*u
 elif kind=='sin':
  A=k*np.sin(q); VA=k*(1-np.cos(q)); B=-2*np.arcsin(u); VB=2*(u*np.arcsin(u)+np.sqrt(1-u*u)-1)
 else:
  A=k*(q+q*q/2); VA=k*(q*q/2+q**3/6); B=2*(np.sqrt(1-2*u)-1); VB=2*((1-2*u)**1.5/3+u-1/3)
 if side=='flat':return R*A/np.sqrt(1-u*u),-R*VA
 return R*(B+2*np.arcsin(u)),R*(-VB+2*(u*np.arcsin(u)+np.sqrt(1-u*u)-1))

def parameters(kind,k,side,P,J):
 u=P*J/(P0*J0); ell,H=laws(kind,k,side,u); g=H/L
 W=J0**2/J*(C-g); WP=-ell; WJ=-J0**2/J**2*(C-g+u*ell/L)
 N=E-P*P/(2*m)-J*J/(2*I); nu=np.pi*N/W
 assert N>0 and W>0 and nu>0
 return nu,nu*(-P/m/N-WP/W),nu*(-J/I/N-WJ/W),ell,-WJ,N

def collision(kind,k,side,P,J,tol):
 nu,dP,dJ,ell,phase,N=parameters(kind,k,side,P,J)
 def rhs(t,z):
  n,p,s,th=z
  return [p/m,-m*nu*nu*n,P/m+m*nu*dP*n*n,J/I+m*nu*dJ*n*n]
 def ret(t,z):return z[0]
 ret.terminal=True;ret.direction=-1
 pn=np.sqrt(2*m*N)
 sol=solve_ivp(rhs,[0,1.1*np.pi/nu],[0,pn,0,0],events=ret,rtol=tol,atol=tol*.05,method='DOP853');assert len(sol.t_events[0])==1
 n,p,s,th=sol.y[:,-1]; en=sol.y[1]**2/(2*m)+m*nu**2*sol.y[0]**2/2+P*P/(2*m)+J*J/(2*I)
 errs=[abs(s-ell),abs(th-phase),abs(p+pn),abs(sol.t[-1]-np.pi/nu),np.max(abs(en-E))]
 return s,th,errs

print('versions',np.__version__,scipy.__version__,'P0,J0,L',P0,J0,L)
for tol in [1e-9,1e-12]:
 errs=[]
 for kind in ['id','sin','quad']:
  for k in [.6,1.,1.6]:
   for side in ['flat','arc']:
    for jratio in [.7,1.,1.2]:
     J=jratio*J0; ptrans=np.sqrt(2*m*(E-J**2/(2*I)))
     for t in [-.18,-.08,0,.08,.18]:
      s,th,e=collision(kind,k,side,t*ptrans,J,tol);errs.append(e)
 print('tol',tol,'collisions',len(errs),'max',np.max(errs,axis=0))
for jratio in [.5,.7,.9,1.,1.1,1.2,1.35]:
 J=jratio*J0; ptrans=np.sqrt(2*m*(E-J**2/(2*I))); t=.18
 s,th,e=collision('id',1.,'flat',t*ptrans,J,1e-12); target,_=laws('id',1.,'flat',t)
 print('sector',jratio,'u/t',J*ptrans/(J0*P0),'shift ratio',s/target,'free phase ratio',J**2/(I*(ptrans**2/m)))
# Full semicircle ray trace with actual numerical scattering, not target shifts.
def trace(p,q,kind,k,J,steps):
 ptrans=np.sqrt(2*m*(E-J**2/(2*I))); phase=0.; pred=0.; mx=0.; pherr=0.
 for i in range(steps):
  v=np.array([-np.cos(q),-np.sin(q)]); normal=np.array([-v[1],v[0]]); r=R*(p*normal-np.sqrt(1-p*p)*v)
  d1=-r[0]/v[0]; assert d1>0; r=r+d1*v;assert abs(r[1])<R
  v[0]*=-1; s,th,_=collision(kind,k,'flat',ptrans*v[1],J,1e-12); r[1]+=s;assert abs(r[1])<R; phase+=th
  d2=-r@v+np.sqrt((r@v)**2+R*R-r@r);r=r+d2*v;assert d2>0 and r[0]>0
  n=r/R; tang=np.array([-n[1],n[0]]); u=tang@v;v-=2*(n@v)*n
  s,th,_=collision(kind,k,'arc',ptrans*u,J,1e-12); ca,sa=np.cos(s/R),np.sin(s/R); rot=np.array([[ca,-sa],[sa,ca]]);r=rot@r;v=rot@v;assert r[0]>0 and r@v<0;phase+=th+J/I*(d1+d2)*m/ptrans
  pp=np.array([-v[1],v[0]])@r/R;qq=np.arctan2(-v[1],-v[0])
  if kind=='id': A=k*q;VA=k*q*q/2;B=2*(A-p);VB=(A-p)**2
  elif kind=='sin': A=k*np.sin(q);VA=k*(1-np.cos(q));B=2*np.arcsin(A-p);VB=2*((A-p)*np.arcsin(A-p)+np.sqrt(1-(A-p)**2)-1)
  else: A=k*(q+q*q/2);VA=k*(q*q/2+q**3/6);B=2*(np.sqrt(1+2*(A-p))-1);VB=2*((1+2*(A-p))**1.5/3-(A-p)-1/3)
  expectedp=A-p;expectedq=B-q;mx=max(mx,abs(pp-expectedp),abs(qq-expectedq));pred+=2*C+P0*R/J0*(2+np.sqrt(1-p*p)-np.sqrt(1-expectedp**2)+VA+VB-expectedp*B);pherr=max(pherr,abs(phase-pred));p,q=pp,qq
 return mx,pherr,phase
errs=[]
for kind in ['id','sin','quad']:
 for k in [.6,1.,1.6]:
  for a in np.linspace(0,2*np.pi,8,endpoint=False):errs.append(trace(.025*np.cos(a),.025*np.sin(a),kind,k,J0,8)[:2])
print('full returns',len(errs)*8,'max map and accumulated phase errors',np.max(errs,axis=0))
for r in [.0,.02,.1,.2]:print('osc cycle',r,trace(r,r,'id',1.,J0,4),'expected',8*C+8*P0*R/J0)
