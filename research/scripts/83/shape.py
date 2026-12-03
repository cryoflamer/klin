from local import *
from shapely import constrained_delaunay_triangles
from scipy.linalg import eigh
from scipy.special import gammainc

def quadpoly(P,order):
 tri=np.array([np.array(t.exterior.coords)[:3] for t in constrained_delaunay_triangles(P).geoms]);a=tri[:,0];b=tri[:,1]-a;c=tri[:,2]-a
 det=abs(b[:,0]*c[:,1]-b[:,1]*c[:,0]);s,w=leggauss(order);s=(s+1)/2;w=w/2;u,v=np.meshgrid(s,s);weights=(w[:,None]*w[None,:]*(1-u)).ravel();u=u.ravel();v=v.ravel();points=a[:,None,:]+b[:,None,:]*u[None,:,None]+c[:,None,:]*((1-u)*v)[None,:,None];return points.reshape(-1,2),(det[:,None]*weights[None,:]).ravel()

def spec(points,weights,h,n):
 alpha=(points[:,0]+1j*points[:,1])/np.sqrt(2*h);M=np.zeros((n,n),complex)
 for i in range(0,len(points),1024):
  aa=alpha[i:i+1024];ww=weights[i:i+1024]/(2*np.pi*h);V=np.empty((n,len(aa)),complex);V[0]=np.exp(-abs(aa)**2/2)*np.sqrt(ww)
  for j in range(1,n):V[j]=V[j-1]*aa/np.sqrt(j)
  M+=V@V.conj().T
 E=eigh(M,eigvals_only=True);return E[-3:][::-1],E.sum()

def run(n,p,a,b):
 k,D,E,cen,z,c,phi=barrier(n,p,a,b,m=513);out=E.difference(D);lobes=[out] if out.geom_type=='Polygon' else list(out.geoms);lobe=max(lobes,key=lambda p:p.area);xy=np.array(lobe.exterior.coords)+cen;xy[:,1]+=np.arcsin(xy[:,0]);xy-=canonical(c);P=Polygon(xy);print('canonical area',P.area,phi,'valid',P.is_valid,flush=True)
 for order in [4,8]:
  pts,w=quadpoly(P,order);area=w.sum();center=np.sum(pts*w[:,None],axis=0)/area;pts-=center;C=(pts*w[:,None]).T@pts/area;lam,V=np.linalg.eigh(C);S=np.diag(np.linalg.det(C)**.25/np.sqrt(lam))@V.T
  if np.linalg.det(S)<0:S[0]*=-1
  pts=pts@S.T;print('geometry',order,area,'cov',lam,'shape',np.sqrt(np.linalg.det(C))/area,'maxrad²/area',np.max(np.sum(pts**2,axis=1))/area,flush=True)
  for r in [.1,.3,1,3,10]:
   h=r*phi/(2*np.pi);N=max(64,int(np.ceil(2*np.max(np.sum(pts**2,axis=1))/(2*h)+30)))
   if N>500:print('skip',N);continue
   eig,tr=spec(pts,w,h,N);print('loc',n,order,r,N,'eigs',eig,'trace',tr,'expected',area/(2*np.pi*h),'disk',-np.expm1(-area/(2*np.pi*h)),flush=True)
if __name__=='__main__':
 for args in [DATA[0],DATA[-1]]:run(*args)
