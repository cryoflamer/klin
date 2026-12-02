import numpy as np
import sys,time

def solve(N, delta='0', dtype=np.longdouble, scale='0.01'):
    T=dtype; phi=np.arctan(T(0.5))+T(delta)/2; c=np.cos(phi); s=np.sin(phi); w=(8+np.sqrt(T(201)))/16; h=T(scale)
    R=-2*(1-w)/3*h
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
        fac*=ks*h/(2*(j+1))
    def plus(v,x,a):
        d=(len(v)-len(x))//2; v[d:d+len(x)]+=a*x
    for r in range(1,N+1):
        powers(r-1,f,fp,2*(N-r+1)+1); powers(r-1,g,gp,3)
        eL=np.zeros(2*r+2,dtype=T); eR=eL.copy()
        for j in range(1,r+1):
            d=r-j; hh=ct[j,:d+1]; hh=np.r_[hh[::-1],hh]
            plus(eL,g[d],2*hh); plus(eR,f[d],2*hh)
        for a in range(1,r):plus(eL,fp[2*a+1,r-a],-2*s*(a+1)*A[a])
        plus(eR,gp[3,r-1],-4*s*R)
        area=T(0)
        for i in range(r):
            for j in range(r-i+1):
                l=r-i-j
                if j>=r:continue
                d=min(i,j)+1
                area+=np.sum(ks[:d]*f[i][i+1:i+1+d]*g[j][j+1:j+1+d]*st[l,:d])*2/s
        hh=fp[2*r+1,0]; mid=r+1
        ar=(eL[mid]+eR[mid])/(2*s*(r+1)*hh[mid]); A.append(ar)
        eL-=2*s*(r+1)*ar*hh
        ff=np.zeros(r+1,dtype=T); gg=ff.copy()
        diff=-eR[mid]/(2*c); ff[0]=(-area+diff)/2; gg[0]=(-area-diff)/2
        summ=-(eL[mid+1:]+eR[mid+1:])/(2*(co[1:r+1]-c))
        diff=-(eL[mid+1:]-eR[mid+1:])/(-2*(c+co[1:r+1]))
        ff[1:]=(summ+diff)/2; gg[1:]=(summ-diff)/2
        f.append(np.r_[ff[::-1],ff]);g.append(np.r_[gg[::-1],gg])
        if r%10==0:print(delta,r,float(ar/A[-2]/h),flush=True)
    return np.array(A)

if __name__=='__main__':
    N=int(sys.argv[1]); delta=sys.argv[2]
    dt=np.float64 if len(sys.argv)>3 and sys.argv[3]=='double' else np.longdouble
    h=sys.argv[4] if len(sys.argv)>4 else '.01'
    start=time.monotonic(); a=solve(N,delta,dt,h)
    np.save(f'a{N}_{delta}_{dt.__name__}_{h}.npy',a)
    print('elapsed',time.monotonic()-start,flush=True)
