import numpy as np
from pathlib import Path

def load(path):
    rows={};meta={}
    for s in Path(path).read_text().splitlines():
        a=s.split()
        if a[0]=='META':meta[int(a[2])]=(int(a[3]),*map(float,a[4:]))
        if a[0]=='ROW':rows.setdefault(int(a[2]),{})[int(a[4]),int(a[5])]=np.array(list(map(float,a[7:])))
    return {j:(meta[j],np.array([[r[i,k] for k in range(5)] for i in range(5)])) for j,r in rows.items() if len(r)==25}

def gauge(a):
    z=a.copy();k=len(a)//2
    F=(a[:,k,0]-a[k,:,0])/2;Fp=(a[:,k,1]-a[k,:,2])/2;Fpp=(a[:,k,3]-a[k,:,5])/2
    z[:,:,0]-=F[:,None]-F[None,:];z[:,:,1]-=Fp[:,None];z[:,:,2]+=Fp[None,:];z[:,:,3]-=Fpp[:,None];z[:,:,5]+=Fpp[None,:];return z

allrows=[]
for m in range(4,11):
    rows=load('m9small.log' if m==9 else f'm{m}.log');c=2 if m%2==0 else 3
    for j,(meta,b) in rows.items():
        allrows.append(b.reshape(-1,10))
        if j-c not in rows:continue
        old,a=rows[j-c];a=a.copy()
        if c%2:a=a[::-1,::-1].copy();a[:,:,1:3]*=-1
        d=np.max(abs(a[:,:,:6]-b[:,:,:6]),axis=(0,1));e=np.max(abs(gauge(a)[:,:,:6]-gauge(b)[:,:,:6]),axis=(0,1));print(m,old[0],meta[0],*(f'{x:.10g}' for x in [d[0],e[0],max(e[1:3]),max(e[3:6]),e[4],e[0]/np.max(abs(gauge(b)[:,:,0]))]),flush=True)
A=np.concatenate(allrows);print('accepted',len(A),'pivot',A[:,6].min(),'res',A[:,7].max(),'sym',A[:,8].max(),'maxit',A[:,9].max(),'twist',A[:,4].min(),A[:,4].max())
