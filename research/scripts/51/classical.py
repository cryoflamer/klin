import numpy as np
from math import factorial
import sys,time

def solve(N, dtype=np.longdouble):
    T=dtype; c=T(2)/np.sqrt(T(5)); s=T(1)/np.sqrt(T(5)); phi=np.arctan2(s,c); w=(8+np.sqrt(T(201)))/16
    R=-2*(1-w)/3
    f=[np.array([.5,.5],dtype=T)]; g=[f[0].copy()]; A=[T(0)]
    fp={}; gp={}
    def powers(j,seq,cache,M):
        cache[1,j]=seq[j]
        for m in range(2,M+1):
            v=np.zeros(m+2*j+1,dtype=T)
            for i in range(j+1):v+=np.convolve(seq[i],cache[m-1,j-i])
            cache[m,j]=v
    ks=np.arange(1,2*N+2,2,dtype=T)
    co=np.cos(ks*phi); si=np.sin(ks*phi)
    ct=np.empty((N+1,N+1),dtype=T); st=ct.copy(); fac=np.ones(N+1,dtype=T)
    for j in range(N+1):
        ct[j]=[co,-si,-co,si][j%4]*fac
        st[j]=[si,co,-si,-co][j%4]*fac
        fac*=ks/(2*(j+1))
    def plus(v,x,a):
        d=(len(v)-len(x))//2; v[d:d+len(x)]+=a*x
    for r in range(1,N+1):
        powers(r-1,f,fp,2*(N-r+1)+1); powers(r-1,g,gp,3)
        eL=np.zeros(2*r+2,dtype=T); eR=eL.copy()
        for j in range(1,r+1):
            d=r-j; h=ct[j,:d+1]; h=np.r_[h[::-1],h]
            plus(eL,g[d],2*h); plus(eR,f[d],2*h)
        for a in range(1,r):plus(eL,fp[2*a+1,r-a],-2*s*(a+1)*A[a])
        plus(eR,gp[3,r-1],-4*s*R)
        area=T(0)
        for i in range(r):
            for j in range(r-i+1):
                l=r-i-j
                if j>=r:continue
                d=min(i,j)+1
                area+=np.sum(ks[:d]*f[i][i+1:i+1+d]*g[j][j+1:j+1+d]*st[l,:d])*2/s
        h=fp[2*r+1,0]; mid=r+1
        ar=(eL[mid]+eR[mid])/(2*s*(r+1)*h[mid]); A.append(ar)
        eL-=2*s*(r+1)*ar*h
        ff=np.zeros(r+1,dtype=T); gg=ff.copy()
        diff=-eR[mid]/(2*c); ff[0]=(-area+diff)/2; gg[0]=(-area-diff)/2
        for k in range(1,r+1):
            summ=-(eL[mid+k]+eR[mid+k])/(2*(co[k]-c))
            diff=-(eL[mid+k]-eR[mid+k])/(-2*(c+co[k]))
            ff[k]=(summ+diff)/2; gg[k]=(summ-diff)/2
        f.append(np.r_[ff[::-1],ff]);g.append(np.r_[gg[::-1],gg])
    return np.array(A),f,g

if __name__=='__main__':
    N=int(sys.argv[1]) if len(sys.argv)>1 else 20
    t=time.monotonic(); a,f,g=solve(N); print('elapsed',time.monotonic()-t)
    for r,v in enumerate(a):print(r, np.format_float_scientific(v,precision=16))
    aa,*_=solve(N,np.float64)
    print('double vs extended relative error',max(abs(a-aa)/np.maximum(1,abs(a))))
