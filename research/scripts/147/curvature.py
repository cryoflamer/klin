from phase import *

def main(path):
 a=np.load(path);V=a['c'];u=a['dv'];sg=int(a['sign']);R=float(a['R']);n=int(np.sqrt(V.shape[1]/2))-1
 def direct(v):
  p=unpack(v,n,R);s=Step(p,3,sg,n,R);t=Step(s.out,3,-sg,n,R);return [p,s.out,t.out],s,t
 p,s,t=direct(V[0]);tr=[points(unpack(v,n,R),11,.75,.5) for v in V];data=[evalpts(a,b) for a,b in zip(p,tr)];g=np.concatenate([a for a,b in data]);q=s.matvec(u[0]);r=t.matvec(q);dg=np.concatenate([tangent(b,n,R,a) for (_,b),a in zip(data,(u[0],q,r))]);print('BASE',np.linalg.norm(g),np.linalg.norm(dg),np.linalg.norm(g+dg),list(map(len,tr)),flush=True)
 def obs(e):
  p,_,_=direct(V[0]+e*u[0]);return np.concatenate([evalpts(a,b)[0] for a,b in zip(p,tr)])
 for e in map(float,sys.argv[2:]):
  gp=obs(e);gm=obs(-e);fd=(gp-gm)/(2*e);q2=(gp+gm-2*g)/(e*e);print('FD',e,np.linalg.norm(fd-dg)/np.linalg.norm(dg),'CURV',np.linalg.norm(q2),'ACT',np.linalg.norm(gp),'LIN',np.linalg.norm(g+e*dg),'REM',np.linalg.norm(gp-g-e*dg),flush=True)
  if e==.01 or e==.05:np.savez('curvature.npz',g=g,dg=dg,q2=q2,base=V,dv=u,sign=sg,R=R)
  h=np.load('curvature.npz')['q2'];print('QUAD',e,np.linalg.norm(g+e*dg+.5*e*e*h),np.linalg.norm(gp-g-e*dg-.5*e*e*h),flush=True)
if __name__=='__main__':main(sys.argv[1])
