from fractions import Fraction as F
from math import comb
from itertools import combinations
import random

def block(D):
    I=list(range(4,D//2+1,2)); c=I[-1]
    B={i:(i-2)*(D-2-i)*comb(D,i) for i in I}
    b={i:F(B[i],B[c]) for i in I}; d={i:D-2*i for i in I}
    return I,c,b,d

def solve_minimax(I,b,d,H):
    R={i:H[i]/b[i] for i in I}; s={i:F(d[i],1)/b[i] for i in I}
    t=max((abs(R[i]-R[j])/(s[i]+s[j]) for i,j in combinations(I,2)),default=F(0))
    lo=max(R[i]-s[i]*t for i in I); hi=min(R[i]+s[i]*t for i in I)
    assert lo<=hi
    tau=(lo+hi)/2
    P={i:b[i]*(R[i]-tau)/d[i] for i in I if d[i]}
    assert all(H[i]==tau*b[i] for i in I if not d[i])
    assert max(map(abs,P.values()),default=0)==t
    return t,tau
rng=random.Random(180)
for D in range(8,258,2):
    I,c,b,d=block(D)
    assert max(b.values())==1
    for trial in range(5):
        H={i:F(rng.randint(-20,20),7) for i in I}; M=max(map(abs,H.values()))
        R={i:H[i]/b[i] for i in I}
        t,tau=solve_minimax(I,b,d,H)
        P={i:b[i]*(R[i]-R[c])/d[i] for i in I if d[i]}
        mx=max(map(abs,P.values()),default=0)
        assert t<=mx
        assert mx<=M*(F(1,2) if D%4==0 else F(1,3))
        diff=max((abs(R[i]-R[i+2]) for i in I[:-1]),default=0)
        assert all(abs(P[i])/b[i]<=diff/4 for i in P)
print('125 degrees 8..256, 5 seeded rational tests per degree: PASS')
for D in [14,18,34,66,130,258,1026]:
    I,c,b,d=block(D); j=c-2
    H={i:b[i]*(1 if i==c else -1) for i in I}
    t,tau=solve_minimax(I,b,d,H)
    assert t>=2/(F(2)+6/b[j])
    print('D',D,'nearest ratio',float(b[j]),'minimax',float(t))
# low physical two-mode minimax, use prior exact affine equations
beta=(F(49,3456)-F(977,12960))/12
delta=F(9,448)*(F(39487,1049760)+F(55,2)*beta)
assert F(977,12960)+12*beta==F(49,3456)
assert F(683,7776)+20*beta==-F(49,3456)
assert F(39487,1049760)+F(55,2)*beta-F(448,9)*delta==0
print('physical two-mode optimum:',beta,delta,F(49,3456))
