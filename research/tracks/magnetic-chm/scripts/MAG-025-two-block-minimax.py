"""Exact two-block lookahead minimax from MAG-024 profile logs.
Generate logs with MAG-024-recursive-control.py b20 and control.
Usage: python MAG-025-two-block-minimax.py b20.log control.log [joint.log]
The optional joint.log is a third calculation at t=optimal ratio.
"""
from fractions import Fraction as F
from math import comb
from itertools import combinations
from pathlib import Path
import re,sys
def read(path,D):
    line=next(l for l in Path(path).read_text().splitlines() if l.startswith('PROFILE ') and f' {D} H ' in l)
    return {int(i):F(int(a),int(b)) for i,a,b in re.findall(r'(\d+): MPQ\((-?\d+),\s*(\d+)\)',line)}
def terms(D,h0,h1):
    I=sorted(h0);c=I[-1]
    assert I==list(range(4,D//2+1,2)) and set(h0)==set(h1)
    b={i:F((i-2)*(D-i-2)*comb(D,i),(c-2)*(D-c-2)*comb(D,c)) for i in I}
    s={i:F(D-2*i)/b[i] for i in I}
    return [(D,i,j,F(9,2)*(h0[i]/b[i]-h0[j]/b[j])/(s[i]+s[j]),F(9,2)*((h1[i]-h0[i])/b[i]-(h1[j]-h0[j])/b[j])/(s[i]+s[j])) for i,j in combinations(I,2)]
def solve(ts):
    M=max([abs(a) for _,_,_,a,b in ts if not b]+[F(0)])
    moving=[(a,b) for _,_,_,a,b in ts if b]
    if not moving:return F(0),M
    for (a,b),(c,d) in combinations(moving,2):
        M=max(M,abs(a*d-b*c)/(abs(b)+abs(d)))
    lo=max(-a/b-M/abs(b) for a,b in moving); hi=min(-a/b+M/abs(b) for a,b in moving)
    assert lo<=hi
    x=(lo+hi)/2
    assert max(abs(a+b*x) for _,_,_,a,b in ts)==M
    return x,M
h={D:(read(sys.argv[1],D),read(sys.argv[2],D)) for D in (28,30)}
T={D:terms(D,*h[D]) for D in h}
B=F("43607922077019555363859243498440768174569318923650655226279378242430068974710909843700155964943331891317/16524734074310268252643595528350509338145264775602603654823244828619021162366223234805430751850397696000000")
for mode,ts in [('28',T[28]),('30',T[30]),('joint',T[28]+T[30]),('gradient upper',[(D,i,j,a*(D-2),b*(D-2)) for D,i,j,a,b in T[28]+T[30]])]:
    t,M=solve(ts)
    print(mode,'t',float(t),'M',float(M),'norms',[float(max(abs(a+b*t) for _,_,_,a,b in T[D])) for D in T], 'active',[(D,i,j) for D,i,j,a,b in ts if abs(a+b*t)==M])
    if mode=='joint':
        print('t exact',t,'b24 exact',B*t)
        assert t==F("41877215641805979844775882330078615807839009485955177769225551406667677521173077943542410724855147735150675647319107/41877454722391687684165559648916212309487426262902739324908696634589738035218761837497846531746121421309703773512193")
        for D,(h0,h1) in h.items():
            predicted={i:h0[i]+t*(h1[i]-h0[i]) for i in h0}
            print('joint H norm',D,float(max(map(abs,predicted.values()))))
            if len(sys.argv)>3:
                assert read(sys.argv[3],D)==predicted
                print('ALL SIX COEFFICIENTS PASS',D)
