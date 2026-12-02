import numpy as np
from numba import njit
from scipy.optimize import minimize
import time

@njit(cache=True)
def solve(N,h,d):
    phi=np.arctan(.5);c=np.cos(phi);s=np.sin(phi)
    f=np.zeros((N+1,2*N+2));g=f.copy();f[0,:2]=.5;g[0,:2]=.5
    a=np.zeros(N+1);b=a.copy()
    fp=np.zeros((2*N+2,N+1,2*N+2));gp=fp.copy()
    ks=np.arange(1,2*N+2,2,dtype=np.float64);co=np.cos(ks*phi);si=np.sin(ks*phi)
    ct=np.zeros((N+1,N+1));st=ct.copy();fac=np.ones(N+1)
    for j in range(N+1):
        if j%4==0:ct[j]=co*fac;st[j]=si*fac
        elif j%4==1:ct[j]=-si*fac;st[j]=co*fac
        elif j%4==2:ct[j]=-co*fac;st[j]=-si*fac
        else:ct[j]=si*fac;st[j]=-co*fac
        fac*=ks*h/(2*(j+1))
    for r in range(1,N+1):
        j=r-1;fp[1,j,:2*j+2]=f[j,:2*j+2];gp[1,j,:2*j+2]=g[j,:2*j+2]
        for m in range(2,2*(N-j)+2):
            length=m+2*j+1
            for i in range(j+1):
                n1=2*i+2;n2=m+2*(j-i)
                fp[m,j,:length]+=np.convolve(f[i,:n1],fp[m-1,j-i,:n2])
                gp[m,j,:length]+=np.convolve(g[i,:n1],gp[m-1,j-i,:n2])
        eL=np.zeros(2*r+2);eR=eL.copy();mid=r+1
        for j in range(1,r+1):
            k=r-j;hh=ct[j,:k+1];hh=np.concatenate((hh[::-1],hh))
            eL[j:2*r+2-j]+=2*hh*g[k,:2*k+2];eR[j:2*r+2-j]+=2*hh*f[k,:2*k+2]
        for k in range(1,r):
            eL-=2*s*(k+1)*a[k]*fp[2*k+1,r-k,:2*r+2]
            eR-=2*s*(k+1)*b[k]*gp[2*k+1,r-k,:2*r+2]
        hh=fp[2*r+1,0,:2*r+2];fac0=2*s*(r+1);tot=(eL[mid]+eR[mid])/(fac0*hh[mid]);dd=d[r-1] if r<=len(d) else 0.
        a[r]=tot/2+dd;b[r]=tot/2-dd;eL-=fac0*a[r]*hh;eR-=fac0*b[r]*hh
        area=0.
        for i in range(r):
            for j in range(r-i+1):
                if j>=r:continue
                l=r-i-j;k=min(i,j)+1
                area+=np.sum(ks[:k]*f[i,i+1:i+1+k]*g[j,j+1:j+1+k]*st[l,:k])*2/s
        ff=np.zeros(r+1);gg=ff.copy();diff=-eR[mid]/(2*c);ff[0]=(-area+diff)/2;gg[0]=(-area-diff)/2
        summ=-(eL[mid+1:]+eR[mid+1:])/(2*(co[1:r+1]-c));diff=-(eL[mid+1:]-eR[mid+1:])/(-2*(c+co[1:r+1]));ff[1:]=(summ+diff)/2;gg[1:]=(summ-diff)/2
        f[r,:2*r+2]=np.concatenate((ff[::-1],ff));g[r,:2*r+2]=np.concatenate((gg[::-1],gg))
    return a,b

if __name__=='__main__':
    for N in [10,20,30,40]:
        t=time.monotonic();a,b=solve(N,.03,np.zeros(6));print(N,time.monotonic()-t,a[1:5],a[-1],flush=True)
