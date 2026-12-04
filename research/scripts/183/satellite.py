import bridge as m
import numpy as np
from scipy.optimize import brentq,root
from math import sqrt,pi,cos,sin
import json
TARGET=-1.01
m.b=brentq(lambda b:m.trace(*m.slopes(*m.parameters(m.a,b)[1:4]))-TARGET,np.deg2rad(65),np.deg2rad(80),xtol=1e-15)
m.angles,m.B,m.C,m.u,m.P=m.parameters(m.a,m.b);m.gw,m.hw=m.slopes(m.B,m.C,m.u);m.D=sqrt((2-TARGET)/4);m.gc=np.array([-m.D/2,-m.D/2]);m.centers=np.array([[-m.D/2,0],[m.D/2,0]])
def kdet(s):
 g=(1-s)*m.gw+s*m.gc;h=(1-s)*m.hw+s*m.hc;A=h.prod();H=h.sum();G=g.sum();return (-H+sqrt(H*H-A*(2-TARGET)))/(A*G)
def F3(z,s,k):
 for _ in range(3):z=m.F(z,s,k)
 return z

def solve(z,s):
 k=kdet(s)
 def fun(z):
  try:return F3(z,s,k)-z
  except ValueError:return [1.,1.]
 r=root(fun,z,tol=1e-11);x=r.x;res=np.linalg.norm(fun(x));sep=np.linalg.norm(m.F(x,s,k)-x)
 if res>1e-11 or sep<1e-5 or np.linalg.norm(x)>.6:raise ValueError('root or separation')
 return x,res,sep

def audit(z,s):
 start,ray,coord=(m.wedge_start,m.wedge_trace,m.wz) if s==0 else (m.circle_start,m.circle_trace,m.cz)
 r,v=start(z);z0=z.copy();err=0.;flight=1e9
 for j in range(6):
  t,i,r,v=ray(r,v);assert i==j%2,(j,i);z=m.step(z,i,s,kdet(s));err=max(err,np.max(abs(z-coord(r,v,i))));flight=min(t,flight)
 return {'hits':6,'map_error':float(err),'min_flight':float(flight),'closure':float(np.linalg.norm(coord(r,v,1)-z0))}

def main():
 s=0.;z,_,_=solve(np.array([-.00855,.00227]),s);z0=z.copy();rows=[];ds=.005;fail=0;minreg=1e9;stop=None
 while True:
  k=kdet(s);x,res,sep=solve(z,s);z=x
  d=1e-6;J=np.column_stack([(F3(z+d*v,s,k)-F3(z-d*v,s,k))/(2*d) for v in np.eye(2)])
  zz=z.copy();margin=1e9
  for i in [0,1]*3:
   t=zz[1]+m.G(i,zz[0],s,k);margin=min(margin,4*m.C[i]*m.u*m.u+t,1-abs(t));zz=m.step(zz,i,s,k)
  rows.append([s,k,*z.tolist(),res,sep,float(np.trace(J)),float(np.linalg.det(J)),float(margin)])
  if s==1:break
  while True:
   ss=min(1.,s+ds)
   try:
    xx,_,_=solve(z,ss)
    if np.linalg.norm(xx-z)>.025:raise ValueError('jump')
    s,z=ss,xx;ds=min(.005,ds*1.2);break
   except ValueError:
    fail+=1;ds*=.5
    if ds<1e-8:
     stop=str(s);break
  if stop is not None:break
 out={'target':TARGET,'alpha_deg':40,'beta_deg':float(np.rad2deg(m.b)),'D':m.D,'rows':rows,'rejected':fail,'stop':stop,'audits':{'wedge':audit(z0,0),'crescent':audit(z,1) if s==1 else None}}
 open('satellite.json','w').write(json.dumps(out,indent=2)+'\n');print('rows',len(rows),'rejected',fail,'first',rows[0],'last',rows[-1],'maxres',max(r[4] for r in rows),'minsep',min(r[5] for r in rows),'trace range',min(r[6] for r in rows),max(r[6] for r in rows),'min inverse margin',min(r[8] for r in rows),'audits',out['audits'],'geometry',out['beta_deg'],out['D'])
if __name__=='__main__':main()
