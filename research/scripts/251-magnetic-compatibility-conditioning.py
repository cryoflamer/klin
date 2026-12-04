from fractions import Fraction as Q
from math import comb, lcm, log2

def operator(D):
    # Unit a for the boundary column (constant scaling only).
    ids=list(range(4,D//2+1,2))
    L=[Q(1)]
    for i in range(0,D,2):L.append(L[-1]*Q(3*i+1-D,2*D-3*i-5))
    B={i:Q(8,D*(D-1))*(i-2)*(D-2-i)*comb(D,i) for i in ids}
    weight={i:L[i//2]*(1 if 2*i==D else 2) for i in ids}
    ellB=sum(weight[i]*B[i] for i in ids)
    W=ellB*D*(D-1)/8
    assert W
    lim=lcm(*range(1,2*D+1))
    assert all(abs(a)<=1 and lim%a.denominator==0 for a in L)
    assert lim%W.denominator==0
    return ids,weight,B,ellB

def solve(D, h, data=None):
    ids,w,B,e=operator(D) if data is None else data
    eps=sum(w[i]*h.get(i,0) for i in ids)/e
    g={i:h.get(i,0)-eps*B[i] for i in ids}
    p={}
    for i in ids[:-1]:
        d=Q(D-3*i-1,2); eprev=Q(2*D-3*(i-2)-5,2)
        p[i]=(g[i]-eprev*p.get(i-2,0))/d
    last=ids[-1]
    assert g[last]==(1+(2*last==D))*Q(2*D-3*(last-2)-5,2)*p.get(last-2,0)
    return eps,p

if __name__=='__main__':
    count=0
    for D in range(8,258,2):
        data=operator(D);ids,w,B,e=data
        rows=[Q(0)]*len(ids)
        for i in ids:
            eps,p=solve(D,{i:1},data)
            rows[0]+=abs(eps)
            for j,key in enumerate(ids[:-1],1): rows[j]+=abs(p[key])
            count+=1
        norm=max(rows)
        if D in (16,32,64,128,256):
            eps,p=solve(D,{4:1},data)
            lg=lambda x:log2(abs(x.numerator))-log2(x.denominator)
            print(D,'log2|eps|',lg(eps),'log2|P|',max(lg(x) for x in p.values() if x),'log2||inverse||',lg(norm))
    print('exact basis solves:',count,'degrees:',125)
