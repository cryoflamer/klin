from fixed import *
from nested import find
parent,Jp=solve(np.array([.74769411,-.64774621]),k,5,kind);Cp=chart(Jp)
for q in [55,89]:
 print('next',q,flush=True);find(parent,Jp,k,5,kind,q,np.geomspace(.0065,.011,10),20)
child,_=solve(np.array(seeds[1][2]),k,40,kind);ch=(orbit(child,k,40,kind)[::5]-parent)@Cp.T;ca=np.arctan2(ch[:,1],ch[:,0])
for angle in [0,np.pi/2,np.pi,3*np.pi/2]:
 for r in [.008,.01,.012,.014,.016]:
  v=np.linalg.solve(Cp,r*np.array([np.cos(angle),np.sin(angle)]))
  pts=samples(parent+v,k,5,kind,8192)
  if len(pts)!=8192:continue
  xy=(pts-parent)@Cp.T;theta=np.arctan2(xy[:,1],xy[:,0]);order=np.argsort(theta);rt=np.linalg.norm(xy[order],axis=1);angles=theta[order];gap=max(np.diff(np.r_[angles,angles[0]+2*np.pi]));rbound=np.interp(ca,angles,rt,period=2*np.pi);ratio=max(np.linalg.norm(ch,axis=1)/rbound);print('parent enclosing',angle,r,'ratio',ratio,'gap',gap,'spread',max(rt)/min(rt),flush=True)
