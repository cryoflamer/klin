import numpy as np
from scipy.signal import convolve2d
from math import comb
import sys

def compute(N, Cstr='0.6', dtype=np.clongdouble):
    real=np.empty((),dtype=dtype).real.dtype.type
    C=real(Cstr); S=np.sqrt(1-C*C); lam=dtype(C+1j*S)
    ij=np.indices((N+1,N+1)); deg=ij.sum(axis=0); mask=deg>N; freq=ij[0]-ij[1]
    phase=lam**freq
    def zero():return np.zeros((N+1,N+1),dtype=dtype)
    one=zero();one[0,0]=1
    def mul(a,b):
        c=zero()
        av=[(d,a[np.arange(d+1),d-np.arange(d+1)]) for d in range(N+1)]
        bv=[(d,b[np.arange(d+1),d-np.arange(d+1)]) for d in range(N+1)]
        av=[(d,v) for d,v in av if np.any(v)]
        bv=[(d,v) for d,v in bv if np.any(v)]
        for i,u in av:
            for j,v in bv:
                d=i+j
                if d<=N:c[np.arange(d+1),d-np.arange(d+1)]+=np.convolve(u,v)
        return c
    def compose(cs,x):
        # cs indexed by ordinary powers
        a=zero()
        for c in cs[::-1]:a=mul(a,x)+c*one
        return a
    def residual(s,cs):
        t=s*phase
        A=compose(cs,s)+compose(cs,t);B=s-t
        Z=mul(A,A)+mul(B,B)-one
        Z[0,0]=0
        # (1+Z)^(-1/2), Z starts at degree 2
        bs=[real(1)]
        for j in range(1,N//2+1):bs.append(-bs[-1]*real(2*j-1)/real(2*j))
        inv=compose(bs,Z)
        wp=compose([i*cs[i] for i in range(1,len(cs))],s)
        r=mul(mul(A,wp)+B,inv)
        return r+r.T
    cs=[real('.5'),real(0),(C-1)/2]+[real(0)]*(N-1)
    s=zero();s[1,0]=s[0,1]=1
    for d in range(3,N+1,2):
        r=residual(s,cs[:d+2]);i=(d+1)//2;j=d-i
        c=-r[i,j].real/(2*(d+1)*comb(d,i));cs[d+1]=c
        for i in range(d+1):
            j=d-i
            if abs(i-j)==1:continue
            den=2*(C-phase[i,j].real)
            s[i,j]=-(r[i,j].real+2*(d+1)*c*comb(d,i))/den
        check=residual(s,cs[:d+2]);err=np.max(np.abs(check[deg<=d]));print(d+1,format(c,'.16g'),format(err,'.4g'),flush=True)
    return cs,s,residual(s,cs)
if __name__=='__main__':
    compute(int(sys.argv[1]) if len(sys.argv)>1 else 23,sys.argv[2] if len(sys.argv)>2 else '0.6')
