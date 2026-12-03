import numpy as np
from scipy.interpolate import CubicSpline
from scipy.sparse import coo_matrix,csr_matrix
from scipy.sparse.linalg import spsolve
from scipy.optimize import brentq
from phase import KS,TW
import sys
class Model:
 def __init__(self,rows,n=2):
    d=rows[:-1,1]; V=rows[:-1,2]-rows[-1,2]; self.m=int(rows[0,0]);self.lo,self.hi=min(d),max(d);self.spl=[CubicSpline(d,np.log(V))]+[CubicSpline(d,np.log(abs(rows[:-1,3+i]))) for i in range(n)];self.n=n
 def deriv(self,x,y,d,L):
    if min(d)<self.lo or max(d)>self.hi:raise ValueError(('spacing',min(d),max(d),self.lo,self.hi))
    v=self.spl[0];a=np.exp(v(d)); b=v(d,1);g1=-a*b;g2=-g1;h11=a*(v(d,2)+b*b);h22=h11.copy();h12=-h11.copy()
    for i,v in enumerate(self.spl[1:],1):
        k=i*TW;a=L*np.exp(v(d));b=v(d,1);c=a*(v(d,2)+b*b);b=a*b;cx=np.cos(k*x);cy=np.cos(k*y);sx=k*np.sin(k*x);sy=k*np.sin(k*y)
        g1-=.5*(b*(cx+cy)+a*sx);g2+=.5*(b*(cx+cy)-a*sy)
        h11+=.5*c*(cx+cy)+b*sx-.5*a*k*k*cx;h22+=.5*c*(cx+cy)-b*sy-.5*a*k*k*cy;h12+=-.5*c*(cx+cy)+.5*b*(sy-sx)
    return g1,g2,h11,h22,h12
class Orbit:
 def __init__(self,m,p,q,j):
    self.q=q;self.rho=p/q;self.m=m;h=q//2
    if j==0 or q%2:
        self.ph=j/2;idx=np.arange(1,h+1 if q%2 else h)
    else:self.ph=p/(2*q);idx=np.arange(h)
    n=len(idx);self.P=coo_matrix((np.r_[np.ones(n),-np.ones(n)],(np.r_[idx,q-idx if j==0 or q%2 else q-idx-1],np.r_[np.arange(n),np.arange(n)])),shape=(q,n)).tocsr();self.v=np.zeros(n);self.x=np.arange(q)*p%q/q+self.ph;self.ids=np.arange(q);self.scale=1.
 def obs(self,model,L,v):
    U=self.P@v;x=self.x+U;y=np.roll(x,-1);d=self.m+self.rho+np.roll(U,-1)-U
    g1,g2,h11,h22,h12=model.deriv(x,y,d,L);g=g1+np.roll(g2,1);diag=h11+np.roll(h22,1);return g,diag,h12,h11,h22,d
 def move(self,model,L):
    v=self.v.copy();q=self.q;i=self.ids;P=self.P
    for it in range(35):
        g,diag,b,*_=self.obs(model,L,v);f=P.T@g;err=max(abs(f))
        if err<3e-16:break
        H=coo_matrix((np.r_[diag,b,b],(np.r_[i,i,(i+1)%q],np.r_[i,(i+1)%q,i])),shape=(q,q)).tocsr();step=spsolve(P.T@H@P,-f)
        for j in range(20):
            w=v+step*2.**(-j)
            try:en=max(abs(P.T@self.obs(model,L,w)[0]))
            except ValueError:continue
            if en<err:break
        else:raise ValueError(('damping',q,L,err))
        v=w
    else:raise ValueError(('iterations',q,L,err))
    self.v=v;g,diag,b,A,B,d=self.obs(model,L,v)
    if max(abs(g))>1e-13 or max(b)>=0:raise ValueError(('invalid',q,L,max(abs(g)),max(b)))
    scale=np.median(-b);a=dd=1.;c=e=0.
    for l,r,k in zip(A,B,b):
        f=-l/k;v=-scale/k;w=(k-r*l/k)/scale;z=-r/k;a,c,e,dd=f*a+v*e,f*c+v*dd,w*a+z*e,w*c+z*dd
    return (2-a-dd)/4,max(abs(g)),min(d),max(d)

def run(rows,n=2):
 m=int(rows[0,0]);model=Model(rows,n);p,q=m,m*m+1;P,Q=q,m*q+p;orbs=[Orbit(m,a,b,j) for a,b in [(p,q),(P,Q)] for j in range(2)]
 def vals(L):return [o.move(model,L) for o in orbs]
 def f(L):
    v=vals(L);return max(v[2][0],v[3][0])-max(v[0][0],v[1][0])
 old=None;cross=None;last=0
 for L in np.linspace(0,1.3,131):
    v=vals(L);r=max(v[0][0],v[1][0]);g=max(v[2][0],v[3][0])-r
    if old is not None and old*g<0 and r>.02:
        cross=brentq(f,last,L,xtol=1e-11);break
    old=g;last=L
 if cross is None:raise ValueError('no crossing')
 v=vals(cross);print('cross',m,n,cross,[a[0] for a in v],max(a[1] for a in v),min(a[2] for a in v),max(a[3] for a in v),flush=True)
if __name__=='__main__':
 a=np.loadtxt(sys.argv[1],skiprows=1)
 for m in range(4,11):
    for n in [1,2]:
        try:run(a[a[:,0]==m],n)
        except Exception as e:print('FAIL',m,n,repr(e),flush=True)
