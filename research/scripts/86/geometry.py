import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'84'))
from transmit import *
from shapely import contains_xy
from shapely.geometry import LineString

def geom(args,order,m=513):
 k,D,E,cen,z,c,phi=barrier(*args,m=m);out=E.difference(D);P=max(list(out.geoms) if out.geom_type!='Polygon' else [out],key=lambda p:p.area);xy=np.asarray(P.exterior.coords)+cen;iy=Gi(xy,k)
 def ct(x):return np.stack((x[:,0],np.arcsin(x[:,0])+x[:,1]),axis=-1)
 ci=canonical(z);co=canonical(c);si=.5*np.ptp(ct(iy)[:,1]);so=.5*np.ptp(ct(xy)[:,1]);bd=np.asarray(D.exterior.coords[:-1])+cen;bt=ct(bd);q=len(bt)
 PP=Polygon(bt)
 def graph(center,span):
  cc=canonical(center); g=PP.intersection(LineString([[-1,cc[1]],[1,cc[1]]]));ls=[g] if g.geom_type=="LineString" else list(g.geoms); ends=[p for a in ls if a.length>4*phi/span for p in [a.bounds[0],a.bounds[2]]];assert ends; p0=min(ends,key=lambda p:abs(p-cc[0]));j=np.argmin(np.linalg.norm(bt-[p0,cc[1]],axis=1));pts=bt[(j+np.arange(-q//2,q-q//2))%q];j=(q+1)//2;ts,ps=pts[:,1],pts[:,0];sg=np.sign(ts[j+1]-ts[j]);lo=hi=j
  while lo>0 and sg*(ts[lo]-ts[lo-1])>0:lo-=1
  while hi+1<q and sg*(ts[hi+1]-ts[hi])>0:hi+=1
  ts,ps=ts[lo:hi+1],ps[lo:hi+1]
  if sg<0:ts,ps=ts[::-1],ps[::-1]
  t0=canonical(center)[1];assert ts[0]<t0-span/2 and ts[-1]>t0+span/2,(ts[0],ts[-1],t0,span)
  return lambda t:np.interp(t,ts,ps)
 bi=graph(z,si);bo=graph(c,so)
 def inside(p):return contains_xy(D,p[:,0]-cen[0],p[:,1]-np.arcsin(p[:,0])-cen[1])
 def side(b,cc,span):
  p=b(cc[1])+phi/span*.5;return 1 if inside(np.array([[p,cc[1]]]))[0] else -1
 ii=side(bi,ci,si);oo=-side(bo,co,so)
 def strip(b,cc,span,side,offset,n):
  u,w=leggauss(n);u=(u+1)/2;w=w/2;t=cc[1]+span*(u-.5);p=b(t)[None,:]+side*phi/span*(u[:,None]+offset);return np.stack((p,np.broadcast_to(t,p.shape)),axis=-1).reshape(-1,2),(phi*w[:,None]*w[None,:]).ravel()
 src,w=strip(bi,ci,si,ii,0,order);dsts=[strip(bo,co,so,sg,off,order)[0] for sg,off in [(oo,0),(-oo,0),(oo,2)]]
 print('geometry',args[0],phi,si,so,ii,oo,'inside',np.average(inside(src),weights=w),*[np.average(inside(p),weights=w) for p in dsts],flush=True)
 for nn in [128,256]:
  ps,ws=strip(bi,ci,si,ii,0,nn);im=ct(G(np.stack((ps[:,0],ps[:,1]-np.arcsin(ps[:,0])),axis=-1),k));u=(im[:,0]-bo(im[:,1]))/(oo*phi/so);good=abs(im[:,1]-co[1])<=so/2;print('classical',nn,*[np.average(good&(u>=a)&(u<=b),weights=ws) for a,b in [(0,1),(-1,0),(2,3)]],flush=True)
 return k,ci,co,phi,src-ci,[p-co for p in dsts],w
