import numpy as np
from pathlib import Path

def gauge(a,b):
 k=len(a)//2
 F=(a[:,k,0]-a[k,:,0])/2;Fp=(a[:,k,1]-a[k,:,2])/2;Fpp=(a[:,k,3]-a[k,:,5])/2
 z=b.copy();z[:,:,0]-=F[:,None]-F[None,:];z[:,:,1]-=Fp[:,None];z[:,:,2]+=Fp[None,:];z[:,:,3]-=Fpp[:,None];z[:,:,5]+=Fpp[None,:];return z

def load(path):
 rows={};meta={}
 for l in Path(path).read_text().splitlines():
  a=l.split()
  if a[0]=='META':meta[int(a[2])]=(int(a[3]),*map(float,a[4:]))
  if a[0]=='ROW':rows.setdefault(int(a[2]),{})[int(a[4]),int(a[5])]=np.array(list(map(float,a[7:]))).reshape(2,10)
 return {j:(meta[j],np.array([[r[i,k] for k in range(5)] for i in range(5)])) for j,r in rows.items() if len(r)==25}
allrows=[]
for m in range(4,11):
 rows=load(f'm{m}.log');c=2 if m%2==0 else 3
 for j,(meta,b) in rows.items():
  allrows.append(b.reshape(-1,10))
  if j-c not in rows:continue
  old,a=rows[j-c];a=a.copy()
  if c%2:a=a[::-1,::-1].copy();a[:,:,:,1:3]*=-1
  print(m,old[0],meta[0], 'offset',meta[-1],end=' ')
  for k in range(2):
   x=gauge(a[:,:,0],a[:,:,k]);y=gauge(b[:,:,0],b[:,:,k]);e=np.max(abs(x[:,:,:6]-y[:,:,:6]),axis=(0,1));print('AB'[k],e[0]/np.max(abs(y[:,:,0])),max(e[1:3]),max(e[3:6]),e[4],end=' ')
  print()
A=np.concatenate(allrows);print('samples',len(A),'surfaces',len(allrows),'pivot',A[:,6].min(),'res',A[:,7].max(),'sym',A[:,8].max(),'it',A[:,9].max(),'mixed',A[:,4].min(),A[:,4].max())
