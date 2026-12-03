import numpy as np
import scipy
from scipy.integrate import solve_ivp
from numpy import sin,cos,arcsin,arctan2,sqrt,pi

def laws(kind,k):
 if kind=='id':return lambda q:k*q,lambda q:k*q*q/2,lambda p:2*p,lambda p:p*p
 if kind=='sin':return lambda q:k*sin(q),lambda q:k*(1-cos(q)),lambda p:2*arcsin(p),lambda p:2*(p*arcsin(p)+sqrt(1-p*p)-1)
 if kind=='quad':return lambda q:k*(q+q*q/2),lambda q:k*(q*q/2+q**3/6),lambda p:2*(sqrt(1+2*p)-1),lambda p:2*((1+2*p)**1.5/3-p-1/3)
 raise ValueError(kind)

def frame(p,q):
 n=np.array([sqrt(1-p*p)*cos(q),sqrt(1-p*p)*sin(q),p]); e=np.array([-sin(q),cos(q),0.]);return n,e

def wrap(x):return arctan2(sin(x),cos(x))

def cross(a,b):
 x,y,z=a;u,v,w=b
 return np.array([y*w-z*v,z*u-x*w,x*v-y*u])

def test(kind,k,p,q,steps,rtol):
 A,VA,B,VB=laws(kind,k);n,e=frame(p,q); z=np.r_[n,e,e,0.]; ac=0.; maxmap=0.; maxphase=0.; maxnorm=0.; minx=1.; maxp=0.
 for i in range(steps):
  pp=A(q)-p; qq=B(pp)-q
  ac+=pi+VA(q)+VB(pp)-pp*B(pp)
  for stage in range(3):
   def rhs(t,z):
    n=z[:3]; nx,ny,nz=n; ang=arctan2(ny,nx)
    if stage==0:h=-pi*nx; grad=np.array([-pi,0.,0.])
    elif stage==1:h=-VA(-ang); grad=A(-ang)*np.array([-ny,nx,0.])/(nx*nx+ny*ny)
    else:h=-VB(nz);grad=np.array([0.,0.,-B(nz)])
    base=-grad+np.dot(n,grad)*n; full=base-h*n
    return np.r_[cross(base,n),cross(base,z[3:6]),cross(full,z[6:9]),h]
   sol=solve_ivp(rhs,[0,1],z,rtol=rtol,atol=rtol*.05,method='DOP853'); assert sol.success
   z=sol.y[:,-1];minx=min(minx,sol.y[0].min());maxp=max(maxp,np.max(abs(sol.y[2])));assert minx>.5 and maxp<.4
  n0,e0=frame(pp,qq); n=z[:3]; ep=cross(n0,e0)
  ang=lambda v:arctan2(ep@v,e0@v)
  gphase=ang(z[3:6]); phase=ang(z[6:9]); maxmap=max(maxmap,np.linalg.norm(n-n0));maxphase=max(maxphase,abs(wrap(phase-ac)),abs(wrap(phase-gphase+z[9])))
  maxnorm=max(maxnorm,abs(n@n-1),abs(z[3:6]@z[3:6]-1),abs(z[6:9]@z[6:9]-1),abs(n@z[3:6]),abs(n@z[6:9]));p,q=pp,qq
 return maxmap,maxphase,maxnorm,gphase,phase,z[9],ac,minx,maxp,p,q

if __name__=='__main__':
 print('versions',np.__version__,scipy.__version__,flush=True)
 for tol in [1e-9,1e-12]:
  errors=[]; mx=[]; pp=[]
  for kind in ['id','sin','quad']:
   for k in [.6,1.,1.6]:
    for a in np.linspace(0,2*pi,4,endpoint=False):
     z=test(kind,k,.025*cos(a),.025*sin(a),8,tol);errors.append(z[:3]);mx.append(z[7]);pp.append(z[8])
  print('tol',tol,'runs',len(errors),'returns',len(errors)*8,'maxmap,phase,norm',np.max(errors,axis=0),'min nx',min(mx),'max nz',max(pp),flush=True)
 for r in [0.,.01,.05,.1,.2]:
  z=test('id',1.,r,r,4,1e-12);print('cycle',r,'geo',z[3],'full',z[4],'integral h',z[5],'action',z[6],'closure',np.hypot(z[-2]-r,z[-1]-r),'errs',z[:3],flush=True)
