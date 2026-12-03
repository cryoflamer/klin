import numpy as np
from pathlib import Path
import sys

def read(path,lens):
 D={};ctrl=[]
 for line in Path(path).read_text().splitlines():
  a=line.split()
  if a[0]!='ROW':continue
  if lens:q,i,j=map(int,a[1:4]);v=np.array(list(map(float,a[4:]))).reshape(2,10)
  else:q,i,j=map(int,a[3:6]);v=np.array(list(map(float,a[7:]))).reshape(2,10)
  D.setdefault(q,np.full((2,5,5,6),np.nan))[:,i,j]=v[:,:6];ctrl.extend(v[:,6:])
 for q,a in D.items():
  assert np.isfinite(a).all();g=a[0];k=2;f=(g[:,k,0]-g[k,:,0])/2;fp=(g[:,k,1]-g[k,:,2])/2;fpp=(g[:,k,3]-g[k,:,5])/2
  a[:,:,:,0]-=f[:,None]-f[None,:];a[:,:,:,1]-=fp[:,None];a[:,:,:,2]+=fp[None,:];a[:,:,:,3]-=fpp[:,None];a[:,:,:,5]+=fpp[None,:]
 return D,np.array(ctrl)
if __name__=='__main__':
 D,ctrl=read('surf5.log',True);E,_=read('std5.log',False)
 for q,a in D.items():
  b=E[q];d=abs(a-b);print(q,'abs',d.max(axis=(1,2)),'relative',d[:,:,:,0].max(axis=(1,2))/abs(b[:,:,:,0]).max(axis=(1,2)))
 print('controls',ctrl.min(axis=0),ctrl.max(axis=0))
 if len(sys.argv)>1:
  from resolution import resize,Step
  p,sign=resize(sys.argv[1],56,.95);s=Step(p,sign,56);x=np.linspace(-.125,.125,5)
  for q,a in D.items():
   b=np.array([[[f.eval(i,j) for j in x] for i in x] for f in (p if q==305 else s.out)])
   d=abs(a-b);print(q,'candidate max',d.max(axis=(1,2)),'relative',d[:,:,:,0].max(axis=(1,2))/abs(b[:,:,:,0]).max(axis=(1,2)))
