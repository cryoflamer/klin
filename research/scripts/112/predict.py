import numpy as np
from phase import profile
from maptest import Model,Orbit
from scipy.optimize import brentq
import sys

def rows(m,K):
    data=[]
    for q in [*range(m-1,m+7),32]:
        A,c,*_=profile(q,K,64);data.append([m,q,A,*c[:4].real])
    return np.array(data)

def run(m,lo,hi,n):
    p,q=m,m*m+1;P,Q=q,m*q+p
    def fun(K):
        model=Model(rows(m,K),n);orbs=[Orbit(m,a,b,j) for a,b in [(p,q),(P,Q)] for j in range(2)]
        for L in np.linspace(0,1,101):v=[o.move(model,L) for o in orbs]
        R=[max(v[0][0],v[1][0]),max(v[2][0],v[3][0])];f=R[1]-R[0]
        print('eval',m,n,K,*R,f,flush=True);return f
    root=brentq(fun,lo,hi,xtol=2e-10);print('ROOT',m,n,root,flush=True)
if __name__=='__main__':
 for m,lo,hi in [(4,.80,.81),(7,.58,.59),(10,.447,.453)]:
    for n in [1,2]:
        try:run(m,lo,hi,n)
        except Exception as e:print('FAIL',m,n,repr(e),flush=True)
