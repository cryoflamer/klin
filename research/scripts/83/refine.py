from shape import *
def run(n,p,a,b):
 k,D,E,cen,z,c,phi=barrier(n,p,a,b,m=513);out=E.difference(D);lobes=[out] if out.geom_type=='Polygon' else list(out.geoms);lobe=max(lobes,key=lambda p:p.area);xy=np.array(lobe.exterior.coords)+cen;xy[:,1]+=np.arcsin(xy[:,0]);xy-=canonical(c);P=Polygon(xy)
 for order in [8,12]:
  pts0,w=quadpoly(P,order);area=w.sum();center=np.sum(pts0*w[:,None],axis=0)/area;pts0-=center
  for degree in [1,3]:
   pts=pts0.copy();t=pts[:,1];s=np.sqrt(np.dot(w,t*t)/area);t=t/s;A=np.vander(t,degree+1,increasing=True);fit=np.linalg.lstsq(A*np.sqrt(w[:,None]/area),pts[:,0]*np.sqrt(w/area),rcond=None)[0];pts[:,0]-=A@fit;C=(pts*w[:,None]).T@pts/area;lam,V=np.linalg.eigh(C);S=np.diag(np.linalg.det(C)**.25/np.sqrt(lam))@V.T
   if np.linalg.det(S)<0:S[0]*=-1
   pts=pts@S.T;print('shape',n,order,degree,np.sqrt(np.linalg.det(C))/area,'maxrad²/area',np.max(np.sum(pts**2,axis=1))/area,flush=True)
   for r in [.3,1,3,10]:
    h=r*phi/(2*np.pi);N=max(64,int(np.ceil(2*np.max(np.sum(pts**2,axis=1))/(2*h)+30)))
    if N>500:continue
    eig,tr=spec(pts,w,h,N);print('loc',n,order,degree,r,N,'eigs',eig,'trace',tr,flush=True)
if __name__=='__main__':
 import sys
 for args in [DATA[0],DATA[-1]]:
  if len(sys.argv)==1 or args[0] in list(map(int,sys.argv[1:])):run(*args)
