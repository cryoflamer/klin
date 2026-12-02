"""Direct modular check of universal normal-form sensitivity."""
from math import comb
P0=1000003
def calc(N,h):
    p=P0; one={(0,0):1}; X={(1,0):1};Y={(0,1):1}
    def add(*ts):
        out={}
        for t in ts:
            for ij,v in t.items():out[ij]=(out.get(ij,0)+v)%p
        return {ij:v for ij,v in out.items() if v}
    def sc(t,c):return {ij:v*c%p for ij,v in t.items() if v*c%p}
    def mul(t,u):
        out={}
        for (i,j),v in t.items():
            for (k,l),w in u.items():
                if i+j+k+l<=N:
                    ij=i+k,j+l;out[ij]=(out.get(ij,0)+v*w)%p
        return {ij:v for ij,v in out.items() if v}
    def powers(t):
        a=[one]
        for _ in range(N):a.append(mul(a[-1],t))
        return a
    def comp(c,t):
        ps=powers(t)
        return add(*(sc(ps[i+1],v) for i,v in enumerate(c) if v))
    coeff=[1]
    for i in range(1,N):
        coeff.append(-sum(h[j-1]*coeff[i-j] for j in range(1,i+1))%p)
    f=[v*pow(i+1,-1,p)%p for i,v in enumerate(coeff)]
    inv=[1]+[0]*(N-1)
    for i in range(2,N+1):inv[i-1]=-comp(f,comp(inv,X)).get((i,0),0)%p
    assert comp(f,comp(inv,X))==X
    a,b=X,Y
    for _ in range(4):
        x=comp(inv,a);pp=add(comp(f,add(x,b)),sc(a,-1));qq=add(comp(inv,pp),sc(x,-1),sc(b,-1));a,b=pp,qq
    ps,qs=powers(a),powers(b);cache={}
    def delta(t):
        out=[]
        for ij,v in t.items():
            if ij not in cache:cache[ij]=add(mul(ps[ij[0]],qs[ij[1]]),{ij:p-1})
            out.append(sc(cache[ij],v))
        return add(*out)
    assert all(sum(ij)>=3 for z in (X,Y) for ij in delta(z))
    def log(t):
        out={};i=0
        while t:
            t=delta(t);i+=1;out=add(out,sc(t,(-1)**(i+1)*pow(i,-1,p)))
            assert i<=N
        return out
    V,W=log(X),log(Y)
    H={(i,j+1):v*pow(j+1,-1,p)%p for (i,j),v in V.items()}
    assert W=={(i-1,j):-i*v%p for (i,j),v in H.items() if i}
    assert all(i>=2 and j>=2 for i,j in H)
    def pois(t,u):
        out={}
        for (i,j),v in t.items():
            for (k,l),w in u.items():
                c=i*l-j*k
                if c and i+j+k+l-2<=N+1:
                    ij=i+k-1,j+l-1;out[ij]=(out.get(ij,0)+c*v*w)%p
        return {ij:v for ij,v in out.items() if v}
    A=H[2,2]
    for deg in range(5,N+2):
        gen={(i-1,j-1):-v*pow(2*A*(j-i),-1,p)%p for (i,j),v in H.items() if i+j==deg and i!=j}
        term=H;i=0
        while term and gen:
            i+=1;term=sc(pois(term,gen),pow(i,-1,p));H=add(H,term);assert i<=N
        assert all(i==j for i,j in H if i+j==deg)
    return H

def test():
    for m in (2,3,4,5):
        N=4*m-1;h=[(-1)**i for i in range(1,N)]
        H=calc(N,h);h[-1]+=1;K=calc(N,h)
        slope=comb(4*m,2*m)*pow(m*(4*m-1),-1,P0)%P0
        assert K[2*m,2*m]-H[2*m,2*m] in (slope,slope-P0)
        assert all(K.get(ij,0)==H.get(ij,0) for ij in set(H)|set(K) if sum(ij)<4*m)
        print(m,H,K,slope)
if __name__=="__main__":test()
