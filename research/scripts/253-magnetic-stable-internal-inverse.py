from fractions import Fraction as Q
from math import comb, sqrt, pi
from pathlib import Path
import json,sys

def data(D):
    ids=list(range(4,D//2+1,2)); lam={0:Q(1)}
    for i in range(0,D,2):lam[i+2]=lam[i]*Q(3*i+1-D,2*D-3*i-5)
    B={i:-Q(2,D*(D-1))*(i-2)*(D-2-i)*comb(D,i) for i in ids}
    w={i:lam[i]*(1 if 2*i==D else 2) for i in ids}
    ell=lambda h:sum(w[i]*h.get(i,0) for i in ids)
    e={i:Q(2*D-3*i-5,4) for i in ids[:-1]}
    A={};tail=abs(w[ids[-1]])
    for i in reversed(ids[:-1]):
        A[i]=tail/(2*abs(lam[i+2])*e[i]);tail+=abs(w[i])
    assert all(abs(lam[i+2])<=abs(lam[i]) for i in ids[:-1])
    assert all(1-abs(lam[i+2]/lam[i])>=Q(D-2*i-2,4*D) for i in ids[:-1])
    assert all(a<=Q(2,3) for a in A.values())
    return ids,lam,B,w,ell,e,A

def evaluate(row):
    D=row['D']; ids,lam,B,w,ell,e,A=data(D)
    h={int(i):Q(c) for i,c in row['h'].items()}; eps=ell(h)/ell(B)
    g={i:h[i]-eps*B[i] for i in ids}
    assert ell(g)==0 and eps==Q(row['epsilon'])
    P={i:sum(w[j]*g[j] for j in ids if j>i)/(2*lam[i+2]*e[i]) for i in e}
    assert P=={int(i):Q(c) for i,c in row['P'].items()}
    norm=lambda x:max(map(abs,x.values()),default=Q(0))
    H=norm(h); G=norm(g); a=max(A.values(),default=Q(0)); N=norm(P)
    assert N<=a*G
    out={'D':D,'eta':str(abs(eps)*norm(B)/H),'g_ratio':str(G/H),'A':str(a),'P_over_g':str(N/G),'bound':str(a*G/H),'actual':str(max(abs(eps),N)/H)}
    print(D,*(f'{float(Q(out[k])):.9f}' for k in ('eta','g_ratio','A','P_over_g','bound','actual')))
    return out

if __name__=='__main__':
    out=[]
    for D in range(8,258,2):
        *_,A=data(D);a=max(A.values(),default=Q(0));assert float(a)<=8/D*(1+sqrt(pi*D/2))
        if D in (16,32,64,128,256):print('tail bound',D,float(a),float(a)*sqrt(D))
    print('rank-independent tail bounds checked for 125 even degrees')
    default=Path(__file__).resolve().parents[1]/'results/252-magnetic-actual-residuals.json'
    rows=json.loads(Path(sys.argv[1] if len(sys.argv)>1 else default).read_text())
    for row in rows:out.append(evaluate(row))
    if len(sys.argv)>2:Path(sys.argv[2]).write_text(json.dumps(out,indent=2)+'\n')
