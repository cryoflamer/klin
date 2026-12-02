import numpy as np
from shapely.geometry import Polygon
import shapely
# Roots and action gaps from executed Research 80 mpcritical.py.
DATA = """275 1.4974 21 1.10758370068586e-9 -0.904514409132580644965111 -0.907736071369158230973216
275 1.49746 21 2.60952056789863e-9 -0.904566236935618652091306 -0.907830764736965749985893
275 1.4975 21 4.4952937955281e-9 -0.90460097102837744770697 -0.907892872409336843264508
445 1.4974 34 1.18382224431625e-10 -0.907726220919571872904233 -0.904519824405851590251026
445 1.49746 34 5.00737670829952e-10 -0.907821549775111849834977 -0.904571989790735807795953
445 1.4975 34 1.25006070545369e-9 -0.907884241345448313843118 -0.904607092712186679779347
1165 1.4974 89 5.66268938487309e-13 -0.904518668459902770624472 -0.907728904012110492328238
1165 1.49746 89 2.66032889009999e-11 -0.90457098588740816822697 -0.907824718498728530238234
1165 1.4975 89 2.73313049103382e-10 -0.904606313937526504167761 -0.90788833040211416643586
1885 1.4974 144 1.15246298907469e-14 -0.907729499241140491252514 -0.904518381677631403360389
1885 1.49746 144 6.12453982528458e-12 -0.907825289052049255086501 -0.904570657645118175168277
1885 1.4975 144 2.0643169586756e-10 -0.907888735960089195168019 -0.904605888752919207979925"""
def step(z,k):
 p,y=z.T;x=np.arcsin(p);t=x+y;u=k*np.sin(t)-p;return np.stack((u,np.arcsin(u)-t),axis=-1)
def G(z,k):
 for _ in range(5):z=step(z,k)
 return z
def Gi(z,k):
 for _ in range(5):
  p,y=z.T;t=np.arcsin(p)-y;u=k*np.sin(t)-p;z=np.stack((u,t-np.arcsin(u)),axis=-1)
 return z
def orbit(z,k,q):
 a=[]
 for j in range(q):a.append(z);z=G(z,k)
 return np.array(a)
def polygon(z,cen):return Polygon(np.asarray(z-cen,float))
def vertices(k,n,a,b,pw):
 q=n//5;A=orbit(np.array([a,0.]),k,q);B=orbit(np.array([b,0.]),k,q)
 ii=np.argsort((-pw*np.arange(q))%q);A=A[ii];B=B[ii];cen=A.mean(axis=0)
 j=min(range(q),key=lambda j:np.sum((A-np.roll(B,j,axis=0))**2));B=np.roll(B,j,axis=0);best=None
 for s in [-1,0,1]:
  v=np.empty((2*q,2),dtype=A.dtype);v[::2]=A;v[1::2]=np.roll(B,s,axis=0);poly=polygon(v,cen)
  if poly.is_valid and (best is None or poly.length<best[0]):best=(poly.length,v,cen)
 assert best is not None
 return best[1:]
def generate(v,k,pw,anchors,m):
 q=len(v)//2;edges=np.zeros((2*q,m,2),dtype=v.dtype);v1=np.roll(v,-1,axis=0);t=np.linspace(0,1,m,dtype=v.dtype)[:,None]
 for a in anchors:
  e=v[a]+(v1[a]-v[a])*t;edges[a]=e
  for sign in [1,-1]:
   w=e.copy();i=a
   for j in range(q//2 if sign==1 else (q-1)//2):
    w=G(w,k) if sign==1 else Gi(w,k);i=(i-2*pw*sign)%(2*q);edges[i]=w
 err=max(np.max(abs(edges[:,0]-v)),np.max(abs(edges[:,-1]-v1)))
 edges[:,0]=v;edges[:,-1]=v1
 return edges,err
def measure(v,cen,k,pw,anchors,m):
 e,err=generate(v,k,pw,anchors,m);x=e[:,:-1].reshape(-1,2)
 if not np.isfinite(x).all():return None
 poly=polygon(x,cen);img=polygon(G(x,k),cen)
 if not poly.is_valid or not img.is_valid:return None
 return img.difference(poly).area,poly.difference(img).area,err,poly.area
def calc(k,n,a,b,pw,gap):
 v,cen=vertices(k,n,a,b,pw);q=n//5;poly=polygon(v,cen);w=np.roll(v,-1,axis=0)
 for m in [8,32,128,512]:
  x=(v[:,None,:]+(w-v)[:,None,:]*np.arange(m)[None,:,None]/m).reshape(-1,2);img=polygon(G(x,k),cen)
  if img.is_valid:print('straight',k,n,m,img.difference(poly).area,poly.difference(img).area,flush=True)
 best=None
 for a in range(0,2*q,2*max(1,q//5)):
  for b in [a+1,(a-1)%(2*q)]:
   R=measure(v,cen,k,pw,[a,b],65)
   if R is not None and (best is None or R[0]<best[0]):best=(R[0],a,b)
 print('best',k,n,best,'gap',gap,flush=True)
 if best is None:return
 for m in [65,129,257,513]:
  R=measure(v,cen,k,pw,best[1:],m)
  if R is not None:print('ref',m,R,'ratio',R[0]/gap,flush=True)
if __name__=='__main__':
 print(np.__version__,shapely.__version__,flush=True)
 for line in DATA.splitlines():
  n,ks,pw,gap,a,b=line.split();n=int(n);pw=int(pw)
  if n==1885 and ks=='1.4974':continue
  calc(float(ks),n,float(a),float(b),pw,float(gap))
  if n==1885 and ks=='1.4975':
   k=np.longdouble(ks);v,cen=vertices(k,n,np.longdouble(a),np.longdouble(b),pw)
   for m in [129,257,513,1025]:
    print('extended',m,measure(v,cen,k,pw,[750,751],m),flush=True)
