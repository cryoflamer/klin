import numpy as np
from scipy.linalg import solve_banded
from finite import orbit,K,tw
from response import response,H

def evaluate(p,q,U,eps,h):
    n=q//2-int(q%2==0);x=np.arange(1,n+1)*p%q/q;u=U[1:n+1].copy()
    for it in range(30):
        t=tw*(x+u);f=np.r_[0,u[:-1]]-2*u+np.r_[u[1:],-u[-1] if q%2 else 0]-K/tw*np.sin(t)-eps/(tw*h)*np.sin(h*t)
        if max(abs(f))<3e-15:break
        ab=np.ones((3,n));ab[1]=-2-K*np.cos(t)-eps*np.cos(h*t);ab[1,-1]-=q%2
        u-=solve_banded((1,1),ab,f)
    else:raise ValueError('iteration')
    u=np.r_[0,u,[] if q%2 else [0],-u[::-1]];x=np.arange(q)*p%q/q+u;t=tw*x
    J=np.eye(2,dtype=np.longdouble)
    for z in K*np.cos(t)+eps*np.cos(h*t):
        z=np.longdouble(z);J=np.array([[1+z,1],[z,1]],dtype=np.longdouble)@J
    g=x[pow(p,-1,q)];return np.array([(2-np.trace(J))/4,2*np.log(np.longdouble(g))-np.log(abs(J[0,1]))],float)

if __name__=='__main__':
    p,q,pp,qq=1,4,0,1;old=None
    while q<=1292:
        old,_=orbit(p,q,old)
        if q in (305,1292):
            B,*_=response(*old)
            for e in (1e-6,1e-7):
                F=np.array([(evaluate(*old,e,h)-evaluate(*old,-e,h))/(2*e) for h in H]).T
                print('FD',q,e,'relative',np.max(abs((F-B)/B),axis=1).tolist(),'values',F.tolist(),flush=True)
        p,q,pp,qq=4*p+pp,4*q+qq,p,q
