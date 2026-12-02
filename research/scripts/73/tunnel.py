import mpmath as mp
import numpy as np
from scipy.linalg import eig_banded,eigh
import scipy
mp.mp.dps=100

def action(r):
    r=mp.mpf(r)
    return 2*mp.sqrt(2)/3 if not r else 4*mp.sqrt(2)/3*(mp.sqrt(1+r)+r*mp.asinh(1/mp.sqrt(r)))

def prefactor(r):
    r=mp.mpf(r);omega=3*mp.sqrt(2*(1+r))
    length=mp.mpf(2)/3 if not r else mp.mpf(4)/3*mp.sqrt((1+r)/r)
    return (4 if not r else 3)*2*omega**mp.mpf('1.5')/mp.sqrt(mp.pi)*length

def ground(r,h,j,M,f=0):
    r,h,f=map(mp.mpf,(r,h,f)); step=3 if r else 6
    ms=list(range(-M+((j+M)%step),M+1,step)); n=len(ms)
    diag=[h*h*(m-f)**2 for m in ms]; a=-2*r if r else -mp.mpf('.5'); b=-mp.mpf('.5') if r else mp.mpf(0)
    bands=np.zeros((3,n)); bands[0]=[float(x) for x in diag];bands[1,:-1]=float(a);bands[2,:-2]=float(b)
    est=eig_banded(bands,lower=True,eigvals_only=True,select='i',select_range=(0,0))[0]
    def count(E):
        d0=diag[0]-E; off=a; cnt=int(d0<0)
        d1=diag[1]-E-off*off/d0; off1=a-off*b/d0
        for i in range(2,n):
            di=diag[i]-E-b*b/d0-off1*off1/d1
            cnt+=int(d1<0)
            off2=a-off1*b/d1
            d0,d1,off1=d1,di,off2
        return cnt+int(d1<0)
    lo=mp.mpf(float(est))-mp.mpf('1e-8');hi=lo+mp.mpf('2e-8');assert count(lo)==0 and count(hi)>0
    while hi-lo>mp.mpf('1e-92'):
        mid=(hi+lo)/2
        if count(mid):hi=mid
        else:lo=mid
    return (hi+lo)/2

def width(r,h,M,f=0):
    n=3 if mp.mpf(r) else 6
    if f==0:
        e=[ground(r,h,j,M) for j in range(n//2+1)]
    else:e=[ground(r,h,j,M,f) for j in range(n)]
    return max(e)-min(e),e

if __name__=='__main__':
    for r in ['0','.1','.5','1']:
        S=action(r);print('rho',r,'S',mp.nstr(S,14),'pref prediction',mp.nstr(prefactor(r),15),flush=True)
        prev=None
        for h in ['.1','.06','.04','.03','.025']:
            M=480 if r in ['.5','1'] and h in ['.03','.025'] else 180
            w,e=width(r,h,M); hh=mp.mpf(h); rate=-hh*mp.log(w); pref=w*mp.exp(S/hh)/mp.sqrt(hh)
            print(h,'width',mp.nstr(w,14),'rate',mp.nstr(rate,12),'pref',mp.nstr(pref,12),'slope',mp.nstr(-mp.log(w/prev[1])/(1/hh-1/prev[0]),10) if prev else '-',flush=True);prev=(hh,w)
            if h=='.025' or M==480:
                ww,ee=width(r,h,420 if M==480 else 240);print('cutoff rel width',mp.nstr(abs(ww-w)/w,5),'abs E',mp.nstr(max(abs(x-y) for x,y in zip(e,ee)),5),flush=True)
    for h in [.1,.06]:
        w,_=width('0',str(h),180);t=float(w)/4
        for k in [0,.1,1,5,20]:
            r=k*t/4;m=np.arange(-120,121);H=np.diag(h*h*m*m)+np.diag(np.full(len(m)-6,-.5),6)+np.diag(np.full(len(m)-6,-.5),-6)+np.diag(np.full(len(m)-3,-2*r),3)+np.diag(np.full(len(m)-3,-2*r),-3)
            E=eigh(H,subset_by_index=(0,5),eigvals_only=True); print(h,k,'gap/t',(E[3]-E[2])/t,'width/t',np.ptp(E[:3])/t,'pred',2*np.sqrt(k*k+1),np.sqrt(k*k+4)-np.sqrt(k*k+1))
    print(np.__version__,scipy.__version__,mp.__version__)
