import numpy as np
from scipy.optimize import root
import json, sys
from math import sqrt,acos,pi

def pars(angles):
 A=1/np.tan(angles); B=1/np.tan(2*angles); C=1/(8*np.sin(angles)**3*np.cos(angles));return A,B,C

def mus(angles):
 A,B,C=pars(angles);b=B[0]-B[1];return np.array([b-4*C[1],b+4*C[0]])
def trace_ray(r,v,angles):
 hits=[]
 for i,a in enumerate(angles):
  e=np.array([np.cos(a),np.sin(a)]); n=np.array([-e[1],e[0]])*(1 if i==0 else -1)
  for t in np.roots([-n[1]/2,n@v,n@r]):
   if abs(t.imag)>1e-10 or t.real<1e-8:continue
   t=t.real; rr=r+t*v+[0,-t*t/2]; vv=v+[0,-t]
   if rr@e>0 and vv@n<0:hits.append((t,i,rr,vv-2*(vv@n)*n))
 return min(hits,key=lambda h:h[0])
def audit(x,angles,A,B,C):
 # reconstruct immediately after preceding wall2 collision from its incoming/outgoing horizontal velocities
 u,v=x[-1],x[0];a=angles[1];c=np.cos(2*a);s=np.sin(2*a); wy=(u-c*v)/s; y=1-(v*v+wy*wy)/2
 r=np.array([y*A[1],y]);vel=np.array([v,wy]);r0=r.copy();v0=vel.copy();err=0;flight=100;J=np.eye(2);prod=1
 for i in range(4):
  j=i%2;u=x[i];v=x[(i+1)%4];tt,jj,r,vel=trace_ray(r,vel,angles);assert j==jj;err=max(err,abs(vel[0]-v),abs(-r[0]-vel[0]*vel[1]-(-A[j]+B[j]*v*v+C[j]*(u-v)**2)));flight=min(flight,tt)
  aa=-2*B[j]*u-2*C[j]*(u-v);dd=2*B[j]*v-2*C[j]*(u-v);bb=2*C[j]*(u-v);prod*=bb;M=np.array([[-aa/bb,-1/bb],[bb-dd*aa/bb,-dd/bb]]);J=M@J
 return {'hits':4,'max_error':err,'closure':float(max(np.max(abs(r-r0)),np.max(abs(vel-v0)))),'min_flight':flight,'trace':float(np.trace(J)),'det':float(np.linalg.det(J))}

a0=acos(-(sqrt(5)-1)/2)/2;gold=np.array([a0,pi-a0]);rows=[]
for mu,nu in [(-.01,-.01),(-.01,-.02),(.01,.01),(-.01,.01),(.01,-.01)]:
 sol=root(lambda angles:mus(angles)-[mu,nu],gold,tol=1e-12);angles=sol.x;assert max(abs(mus(angles)-[mu,nu]))<1e-11
 A,B,C=pars(angles);aa=A[0]-A[1];b=B[0]-B[1];K=b+4*(C[0]-C[1]);mu,nu=mus(angles);v0=sqrt(4*aa/K);x0=np.array([v0/2,-v0/2]*2);central=audit(x0,angles,A,B,C);sat=[]
 if mu/b>0 and nu/b>0:
  v=sqrt(4*aa/(K+3*mu*nu/b));
  for sr,sw in [(1,1),(1,-1),(-1,1),(-1,-1)]:
   r=sr*v*sqrt(nu/b);w=sw*v*sqrt(mu/b);s=-r*w/v;m=(s+v)/2;n=(s-v)/2;a=(r+w)/2;bb=(r-w)/2;x=np.array([m+a,n+bb,m-a,n-bb]);aud=audit(x,angles,A,B,C);pred=-b**3*mu*nu*(K+3*mu*nu/b)/(64*C[0]**3*C[1]**3);assert abs(2-aud['trace']-pred)<1e-12;sat.append({'r':r,'w':w,'v':v,'velocities':x.tolist(),'pred_defect':pred,**aud})
 rows.append({'mu':mu,'nu':nu,'angles_deg':np.rad2deg(angles).tolist(),'central':central,'satellites':sat})
for row in rows:print(row['mu'],row['nu'],row['angles_deg'],row['central']['trace'],[s['trace'] for s in row['satellites']])
all_aud=[a for r in rows for a in [r['central']]+r['satellites']];print('hits',sum(a['hits'] for a in all_aud),'max err',max(a['max_error'] for a in all_aud),'max closure',max(a['closure'] for a in all_aud),'min flight',min(a['min_flight'] for a in all_aud));print(sys.version,np.__version__);open('check.json','w').write(json.dumps(rows,indent=2)+'\n')
