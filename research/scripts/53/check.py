import numpy as np
import sympy as S
from math import comb

def solve(N, theta, h):
    T=np.longdouble; phi=theta/2; c=np.cos(phi); s=np.sin(phi); w=(8+np.sqrt(T(201)))/16; h=T(h)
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
    return np.array(A)

def moment(d):return np.longdouble(comb(2*d,d))/np.longdouble(4)**d

def check():
    T=np.longdouble; pi=np.arccos(T(-1))
    print('numpy',np.__version__,'sympy',S.__version__,'nmant',np.finfo(T).nmant)
    k,D,v,dv,tw=S.symbols('k D v dv tw', nonzero=True, real=True)
    expr=-k*v*dv*S.cot(k*D/2)/4+tw*k*k*v*v/(16*S.sin(k*D/2)**2)
    print('discrete singular part:',S.series(expr,D,0,2))
    base=solve(5,2*np.arctan(T('.5')),T('.01'))
    print('baseline', [float(base[r]/T('.01')**r) for r in range(1,6)])
    for p,q in [(1,7),(3,20),(5,34)]:
        Q=np.lcm(2,q); m=Q//2-1; n=2*m
        print('resonance',p,q,'m',m,'first',n)
        for d in ['1e-8','1e-10','1e-12']:
            results=[]
            for sign in [1,-1]:
                D=T(d)*sign; h=abs(D); a=solve(n+3,2*pi*p/q+D,h)
                res=np.array([a[n+l]/h**(n+l)*D**(l+1) for l in range(4)])
                results.append(res)
            res=(results[0]+results[1])/2
            ratios=res[1:]/res[:-1]
            pred=np.array([-T(n+l+2)/(n+l+1)*moment(n+l)/moment(n+l+1) for l in range(1,4)])
            print(d,'mean residues',*[float(x) for x in res], 'ratios',*[float(x) for x in ratios], 'pred',*[float(x) for x in pred], 'relative errors',*[float(x) for x in abs(ratios/pred-1)])
if __name__=='__main__':check()
