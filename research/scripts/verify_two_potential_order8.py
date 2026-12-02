"""Exact formal phase control through eps^8 for two independent potentials."""
import sympy as sp
from functools import lru_cache
import time
# exact implementation with rational gaussian field
from sympy import QQ_I as F, Rational as Q
zq=F(3,-4)/5
iq=F(0,1); one=F.one;zero=F.zero
@lru_cache(None)
def powq(n,deg,side):
    c,cc=(one,one) if side==0 else (one-iq/2,one+iq/2)
    v={n:one}
    for _ in range(deg):
        w={}
        for m,x in v.items():
            if m:w[m-1]=w.get(m-1,zero)+m*c*x
            w[m+1]=w.get(m+1,zero)+cc*x
        v=w
    return v
def epq(c,N):
    res=[{0:one}]+[{} for _ in range(N)]
    for r in range(1,N+1):
        for s in range(1,r+1):
            if not c[s]:continue
            u=iq*F(c[s])*s/r
            for j,y in res[r-s].items():res[r][j+s+2]=res[r].get(j+s+2,zero)+u*y
    return res
def phaseq(n,L,R,N):
    le,re=epq(L,N),epq(R,N)
    @lru_cache(None)
    def zz(m):return zq**(m-n)
    def apply(poly,v,side):
        w={}
        for m,x in v.items():
            if not x:continue
            for deg,y in poly.items():
                if not y:continue
                for l,t in powq(m,deg,side).items():w[l]=w.get(l,zero)+x*y*t
        return w
    def add(v,w,s=one):
        for m,x in w.items():v[m]=v.get(m,zero)+s*x
    def act(r,v):
        w={}
        for s in range(r+1):
            u=apply(re[s],v,1);u={m:x*zz(m) for m,x in u.items()}
            add(w,apply(le[r-s],u,0))
        return w
    V=[{n:one}];lam=[one]
    for r in range(1,N+1):
        w={}
        for s in range(1,r+1):add(w,act(s,V[r-s]))
        lam.append(w.get(n,zero))
        for s in range(1,r):add(w,V[r-s],-lam[s])
        V.append({m:x/(one-zz(m)) for m,x in w.items() if m!=n and x})
    log=[zero]*(N+1)
    for r in range(1,N+1):log[r]=lam[r]-sum((s*log[s]*lam[r-s]/r for s in range(1,r)),zero)
    out=[F.to_sympy(x/iq) for x in log]
    assert all(x.is_Rational for x in out)
    return out
d=Q(1);a=Q(4,5);e=Q(613407,1258400);b=Q(214,1125)
Lq=[0,-2*d/3,2*(2*d*d-a)/4,2*(-5*d**3+5*d*a-e)/5,2*(14*d**4-21*d*d*a+3*a*a+6*d*e-b)/6]+[0]*8
Rq=[0,Q(8,5)*d/3,Q(8,5)*a/4,Q(8,5)*e/5,Q(8,5)*b/6]+[0]*8
st=time.time()
print(phaseq(0,Lq,Rq,6),time.time()-st)
def exactcols(L,R,N,ns):
    base=[phaseq(n,L,R,N)[N] for n in ns]
    cs=[]
    for side,idx in [(0,N-1),(1,N-1),(0,N),(1,N)]:
        l,r=L.copy(),R.copy();[l,r][side][idx]+=1
        cs.append([phaseq(n,l,r,N)[N]-v for n,v in zip(ns,base)])
    return base,cs
st=time.time()
base6,cs6=exactcols(Lq,Rq,6,[0,1,2])
M6=sp.Matrix([[(c[i]-c[0]) for c in cs6] for i in [1,2]])
b6=sp.Matrix([base6[0]-base6[i] for i in [1,2]])
print('rank',M6.rank(),'elapsed',time.time()-st)
x6=M6[:,:2].inv()*b6
print('x6',x6, [float(x) for x in x6])
Lq[5],Rq[5]=x6
for n in [0,1,2,3,7]:
 print(n,phaseq(n,Lq,Rq,6)[6])
st=time.time()
base8,cs8=exactcols(Lq,Rq,8,[0,1,2,3])
M8=sp.Matrix([[(c[i]-c[0]) for c in cs8] for i in [1,2,3]])
b8=sp.Matrix([base8[0]-base8[i] for i in [1,2,3]])
print('ranks',M8.rank(),M8.row_join(b8).rank(),'elapsed',time.time()-st)
print('null left',M8.T.nullspace())
print('residual', (M8.T.nullspace()[0].T*b8)[0])
print('M8',M8)
st=time.time()
nv=M6.nullspace()
print(nv)
w=M8.T.nullspace()[0]
def obs(L,R):
    vals=[phaseq(n,L,R,8)[8] for n in range(4)]
    return (w.T*sp.Matrix([vals[0]-v for v in vals[1:]]))[0]
o0=(w.T*b8)[0]
for v in nv:
    l,r=Lq.copy(),Rq.copy()
    for a,(side,idx) in zip(v,[(0,5),(1,5),(0,6),(1,6)]):[l,r][side][idx]+=a
    o=obs(l,r);print('obstruction sensitivity',o-o0,'elapsed',time.time()-st,flush=True)
    if o!=o0:
        alpha=-o0/(o-o0)
        print('alpha',alpha,float(alpha))
        for a,(side,idx) in zip(v,[(0,5),(1,5),(0,6),(1,6)]):[Lq,Rq][side][idx]+=alpha*a
        print('recheck',obs(Lq,Rq))
        break
st=time.time()
base8a,cs8a=exactcols(Lq,Rq,8,[0,1,2,3])
M8a=sp.Matrix([[(c[i]-c[0]) for c in cs8a] for i in [1,2,3]])
assert M8a==M8
b8a=sp.Matrix([base8a[0]-base8a[i] for i in [1,2,3]])
x8=M8a[:2,:2].inv()*b8a[:2,0]
assert M8a[:,:2]*x8==b8a
Lq[7],Rq[7]=x8
print('L',Lq[:9])
print('R',Rq[:9])
print('float L',[float(x) for x in Lq[:9]])
print('float R',[float(x) for x in Rq[:9]])
for n in [0,1,2,3,5,9]:
    pp=phaseq(n,Lq,Rq,8)
    assert pp[2]==-Q(7,55)*(n+Q(1,2))**2-Q(101,660) and pp[4]==pp[8]==0
    assert pp[6]==phaseq(0,Lq,Rq,6)[6]
    print(n,pp[2],pp[4],pp[6],pp[8],flush=True)
print('elapsed',time.time()-st)

assert M6.rank()==2 and M8.rank()==2 and M8.row_join(b8).rank()==3
assert obs(Lq,Rq)==0
assert phaseq(0,Lq,Rq,6)[6]==Q(1462742054035037,24103923386400000)
print('All exact checks passed; SymPy',sp.__version__)
