import numpy as np
from math import gcd, comb
T=np.longdouble

def solve(N,theta,B=None,T=np.longdouble,scale=1,res=None):
    B={} if B is None else B; h=T(scale); phi=T(theta)/2;c=np.cos(phi);s=np.sin(phi)
    f=[np.array([.5,.5],dtype=T)];g=[f[0].copy()];A=[T(0)];R=[T(0)];fp={};gp={}
    def powers(j,seq,cache,M):
        cache[1,j]=seq[j]
        for m in range(2,M+1):
            v=np.zeros(m+2*j+1,dtype=T)
            for i in range(j+1):v+=np.convolve(seq[i],cache[m-1,j-i])
            cache[m,j]=v
    ks=np.arange(1,2*N+2,2,dtype=T);co=np.cos(ks*phi);si=np.sin(ks*phi);ct=[];st=[];fac=np.ones(N+1,dtype=T)
    for j in range(N+1):
        ct.append([co,-si,-co,si][j%4]*fac);st.append([si,co,-si,-co][j%4]*fac);fac=fac*ks*h/(2*(j+1))
    def plus(v,x,a):
        d=(len(v)-len(x))//2;v[d:d+len(x)]+=a*x
    for r in range(1,N+1):
        powers(r-1,f,fp,2*(N-r+1)+1)
        powers(r-1,g,gp,2*(N-r+1)+1 if B.get("symmetric",False) else min(2*(N-r+1)+1,2*max(B,default=1)+1))
        eL=np.zeros(2*r+2,dtype=T);eR=eL.copy()
        for j in range(1,r+1):
            d=r-j;hh=ct[j][:d+1];hh=np.r_[hh[::-1],hh];plus(eL,g[d],2*hh);plus(eR,f[d],2*hh)
        for a in range(1,r):
            if A[a]:plus(eL,fp[2*a+1,r-a],-2*s*(a+1)*A[a])
            if R[a]:plus(eR,gp[2*a+1,r-a],-2*s*(a+1)*R[a])
        hh=fp[2*r+1,0];mid=r+1;fac=2*s*(r+1);tot=(eL[mid]+eR[mid])/(fac*hh[mid])
        br=tot/2 if B.get("symmetric",False) else T(B.get(r,0))*h**r;ar=tot-br
        A.append(ar);R.append(br);eL-=fac*ar*hh;eR-=fac*br*hh
        if res and r==N:
            p,q=res;Q=2*q//gcd(2,q);sig=(-1)**(p*Q//q);return eL[-1]+sig*eR[-1],np.array(A),np.array(R),tot
        area=T(0)
        for i in range(r):
            for j in range(r-i+1):
                l=r-i-j
                if j>=r:continue
                d=min(i,j)+1;area+=np.sum(ks[:d]*f[i][i+1:i+1+d]*g[j][j+1:j+1+d]*st[l][:d])*2/s
        ff=np.zeros(r+1,dtype=T);gg=ff.copy();diff=-eR[mid]/(2*c);ff[0]=(-area+diff)/2;gg[0]=(-area-diff)/2
        summ=-(eL[mid+1:]+eR[mid+1:])/(2*(co[1:r+1]-c));diff=-(eL[mid+1:]-eR[mid+1:])/(-2*(c+co[1:r+1]));ff[1:]=(summ+diff)/2;gg[1:]=(summ-diff)/2
        f.append(np.r_[ff[::-1],ff]);g.append(np.r_[gg[::-1],gg])
    return np.array(A),np.array(R)

def cos_power(d):
    return np.array([T(comb(d,j))*T(.5)**d for j in range(d+1)])

def slope_odd(m,phi,A1,B1):
    s=np.sin(phi);c=np.cos(phi);ks=np.arange(-(2*m-1),2*m,2,dtype=T)
    F=s*m*cos_power(2*m-1)/(c+np.cos(ks*phi));k3=np.arange(-3,4,2,dtype=T)
    diff=-2*s*(A1-B1)*cos_power(3)/(c+np.cos(k3*phi))
    dsum=-12*s*(A1-B1)*np.convolve(cos_power(2),F)+2*s*m*(2*m-1)*np.convolve(cos_power(2*m-2),diff)
    h=cos_power(2*m+1);mid=m+1
    return dsum[-1]-dsum[mid]*h[-1]/h[mid]

def tune(p,q,B):
    Q=2*q//gcd(2,q);m=Q//2-1;theta=2*np.arccos(T(-1))*p/q;sig=(-1)**(p*Q//q);j=m if sig==-1 else m-1
    E,A,R,tot=solve(m,theta,B,res=(p,q));slope=4*np.sin(theta/2)*(m+1)*T(.5)**(2*m+1) if sig==-1 else slope_odd(m,theta/2,A[1],R[1])
    new=dict(B);new[j]=T(B.get(j,0))-E/slope
    Enew,*_=solve(m,theta,new,res=(p,q));print('res',p,q,'j',j,'E',E,'slope',slope,'B',new[j],'residual',Enew,'rel',abs(Enew/E),flush=True)
    return new

if __name__=='__main__':
    B={1:-2*(1-(8+np.sqrt(T(201)))/16)/3}
    base=B.copy();resonances=[(1,7),(3,20),(5,34),(9,61)]
    for p,q in resonances:B=tune(p,q,B)
    print('B',B,flush=True)
    for p,q in resonances:
        N=2*q//gcd(2,q)//2-1;theta=2*np.arccos(T(-1))*p/q
        E,*_=solve(N,theta,B,res=(p,q));print('recheck',(p,q),E,flush=True)
    N=80;theta=2*np.arctan(T('.5'));h=T('.01')
    for label,profile in [('baseline',base),('tuned',B),('symmetric',{'symmetric':True})]:
        a,b=solve(N,theta,profile,scale=h)
        print(label,flush=True)
        for r in (10,20,30,40,50,60,70,80):
            print(r,float(a[r]/a[r-1]/h),float(np.log10(max(abs(a[r]),abs(b[r])))-r*np.log10(h)),flush=True)
