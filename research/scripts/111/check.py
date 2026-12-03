import mpmath as mp
import numpy as np
from scipy.linalg import solve_banded
mp.mp.dps=45
Ks=['.804725446277794','.721016128065553','.647356321036747','.584791177298598','.532152919285599','.487794620108218','.450173079046931']
Lc=[.773238983277930,.689507643058055,.617828606500335,.557771903947075,.507617066769675,.465529938800587,.429925538682086]
def branch(q,j,K):
    half=q//2
    if j==0 or q%2:
        ph=mp.mpf(j)/2; idx=list(range(1,half+1 if q%2 else half)); l=0;r=-1 if q%2 else 0
    else:
        ph=mp.mpf(1)/(2*q);idx=list(range(half));l=r=-1
    x=[mp.mpf(i)/q+ph for i in idx]; xf=np.array(list(map(float,x))); n=len(x);u=np.zeros(n)
    if q>=100:
        h=float(mp.acosh(1+K/2));u=2/np.pi*np.arctan(np.exp(h*q*(xf-.5)))-xf; ks=[float(K)]
    else:ks=np.linspace(0,float(K),201)
    for k in ks:
        for it in range(50):
            g=np.r_[l*u[0],u[:-1]]-2*u+np.r_[u[1:],r*u[-1]]-k/(2*np.pi)*np.sin(2*np.pi*(xf+u))
            if max(abs(g))<2e-14:break
            ab=np.ones((3,n));ab[1]=-2-k*np.cos(2*np.pi*(xf+u));ab[1,0]+=l;ab[1,-1]+=r
            u+=solve_banded((1,1),ab,-g)
        else:raise ValueError(('seed',q,j,k))
    u=list(map(mp.mpf,u));tw=2*mp.pi
    for it in range(12):
        g=[(u[i-1] if i else l*u[0])-2*u[i]+(u[i+1] if i+1<n else r*u[-1])-K/tw*mp.sin(tw*(x[i]+u[i])) for i in range(n)]
        if max(map(abs,g))<mp.mpf('1e-39'):break
        d=[-2-K*mp.cos(tw*(a+b)) for a,b in zip(x,u)];d[0]+=l;d[-1]+=r;v=[-a for a in g]
        for i in range(1,n):f=1/d[i-1];d[i]-=f;v[i]-=f*v[i-1]
        v[-1]/=d[-1]
        for i in range(n-2,-1,-1):v[i]=(v[i]-v[i+1])/d[i]
        u=[a+b for a,b in zip(u,v)]
    else:raise ValueError('polish')
    if q%2:U=[mp.mpf(0)]+u+[-a for a in u[::-1]]
    elif j==0:U=[mp.mpf(0)]+u+[mp.mpf(0)]+[-a for a in u[::-1]]
    else:U=u+[-a for a in u[::-1]]
    X=[mp.mpf(i)/q+ph+a for i,a in enumerate(U)];res=max(abs(U[i-1]-2*U[i]+U[(i+1)%q]-K/tw*mp.sin(tw*X[i])) for i in range(q));W=mp.fsum((1/mp.mpf(q)+U[(i+1)%q]-U[i])**2/2+K/tw**2*(1-mp.cos(tw*X[i])) for i in range(q));return W,res

def data(q,K):
    a,b=[branch(q,j,K) for j in range(2)];return min(a[0],b[0]),abs(a[0]-b[0]),(a[0]+b[0])/2,max(a[1],b[1])

def cont(s):
    e=mp.findroot(lambda loge:2*mp.sqrt(2/(2+mp.exp(loge)))*mp.ellipk(2/(2+mp.exp(loge)))-s, (mp.log(32)-s-.2,mp.log(32)-s+.2))
    e=mp.exp(e); k2=2/(2+e)
    V=mp.sqrt(1+e/2)*mp.ellipe(k2)-e*s/8-1
    stiff=e*mp.sqrt(1+e/2)/mp.ellipe(k2)
    return V,stiff
if __name__=='__main__':
 for m,kk,L in zip(range(4,11),Ks,Lc):
    K=mp.mpf(kk);h=mp.acosh(1+K/2);rho=2/(m+mp.sqrt(m*m+4));d=m+rho
    v={q:data(q,K) for q in [m-1,m,m+1,m+2,m+3,m+4,m+5,m+6,100,140]};w=v[140][1];I=v[m][0]-v[140][0];avg=v[m][2]-v[140][2];z=mp.exp(-h*d);s=h*d
    base=h*h*I*mp.exp(-h*rho)
    Vm,_=cont(h*m);_,D=cont(s);stiff=avg/Vm*D/8*h*h
    j=m+6; tail=(v[j][2]-v[140][2])/mp.exp(-h*j);tailstiff=tail*h*h*z*D/(32*z)
    gap=w+(v[m][1]-w)**(1-rho)*(v[m+1][1]-w)**rho
    print(m,'interp',float(2*mp.pi**2*gap/stiff/L),'tail_interp',float(2*mp.pi**2*gap/tailstiff/L),'gap_interp',float(gap/w),'coeffs', [float((v[q][1]/w-1)*mp.exp(h*q)) for q in [m,m+1,m+4,m+6]],'base',float(2*mp.pi**2*w/base/L),'gap_ratio',float(v[m][1]/w),'gap_next',float(v[m+1][1]/w),'avg/min',float(avg/I),'shape_stiff/base',float(stiff/base),'tail_stiff/base',float(tailstiff/base),'corr',float(2*mp.pi**2*v[m][1]/stiff/L),'corr_inf',float(2*mp.pi**2*w/stiff/L),'tail_corr',float(2*mp.pi**2*v[m][1]/tailstiff/L),'res',float(max(a[3] for a in v.values())),flush=True)
    print('  data',[(q,float((v[q][2]-v[140][2])/mp.exp(-h*q)),float(v[q][1]/w)) for q in range(m-1,m+7)],flush=True)
 for s in [6,8,10,12]:
    V,D=cont(mp.mpf(s));z=mp.exp(-s); print("asympt",s,float((V/(4*z)-1)/z),3-2*s,float((D/(32*z)-1)/z),20-8*s)
