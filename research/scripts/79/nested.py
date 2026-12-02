from probe import *
from scipy.optimize import root

def find(center,J,k,n,kind,q,radii,angles=16):
 C=chart(J); Ci=np.linalg.inv(C);found=[]
 for r in radii:
  for a in np.linspace(0,2*np.pi,angles,endpoint=False):
   def fun(v):
    z=center+Ci@(r*v);w,M=it(z,k,n*q,kind);return C@(w-z)/r,C@(M-np.eye(2))@Ci
   sol=root(fun,[np.cos(a),np.sin(a)],jac=True,tol=1e-10);z=center+Ci@(r*sol.x);w,M=it(z,k,n*q,kind)
   if not np.isfinite(w).all() or np.linalg.norm(w-z)>2e-12:continue
   o=orbit(z,k,n*q,kind)[::n];v=(o-center)@C.T; rr=np.linalg.norm(v,axis=1)
   if min(rr)<1e-7 or max(rr)>max(radii)*2 or min(np.linalg.norm(v[1:]-v[0],axis=1))<1e-7:continue
   if any(np.min(np.linalg.norm(o-z0,axis=1))<1e-7 for z0,_,_,_ in found):continue
   th=np.arctan2(v[:,1],v[:,0]); inc=np.angle(np.exp(1j*(np.roll(th,-1)-th))); wnum=sum(inc)/(2*np.pi)
   tr=np.trace(M);found.append((z,M,rr,wnum));print('found',kind,k,n,q,'z',z,'tr',tr,'r',min(rr),max(rr),'wind',wnum,flush=True)
 return found
if __name__=='__main__':
 for kind,n,seed,ks in [(0,7,[-.457404122,0],[.898,.897,.896,.89,.902]),(1,5,[.74769411,-.64774621],[1.49,1.491,1.492,1.497,1.498])]:
  for k in ks:
   z,J=solve(np.array(seed),k,n,kind)
   if z is None or abs(np.trace(J))>=2:continue
   w=np.arccos(np.trace(J)/2)/(2*np.pi);print('parent',kind,k,w,flush=True)
   for q in ([3,5,8] if w>.32 else [4,7]):
    find(z,J,k,n,kind,q,np.geomspace(.0002,.02,12),12)
