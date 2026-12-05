import sympy as s
from sympy.polys.rings import ring
from sympy import QQ,QQ_I
N=13
R,x,y=ring('x,y',QQ)
def tr(p,n=N):return R.from_dict({m:c for m,c in p.items() if sum(m)<=n})
def mul(a,b):return tr(a*b)
def uni(cs,a):
 p=R.zero
 for c in reversed(cs):p=mul(p,a)+c
 return p
z=s.symbols('z');h=1/s.sqrt(2);c=s.series(s.cos(h*z),z,0,N+1).removeO();sn=s.series(s.sin(h*z),z,0,N+1).removeO()
# K and reciprocal f' in scaled coordinates
K=s.series(s.Rational(7,8)*sn**4+s.Rational(223,80)*sn**6+s.Rational(1439989,237440)*sn**8+s.Rational(4177661533,370406400)*sn**10,z,0,N).removeO()
# Hgeom=(2 cos-1)/(cos-sin/sqrt2)
H=s.series((2*c-1)/(c-sn/s.sqrt(2)),z,0,N).removeO()-s.integrate(K,z)
f=s.integrate(s.series(1/H,z,0,N).removeO(),z).expand()
print('f',f,flush=True)
cs=[QQ.convert(f.coeff(z,j)) for j in range(N+1)]
# inverse f series using triangular reversion in univariate then evaluate
U,t=ring('t',QQ)
def cut(p):return U.from_dict({m:c for m,c in p.items() if m[0]<=N})
def evu(cs,a):
 p=U.zero
 for c in reversed(cs):p=cut(p*a)+c
 return p
iv=t
for n in range(2,N+1):iv-=evu(cs,iv).get((n,),0)*t**n
ics=[iv.get((j,),0) for j in range(N+1)]
X,Y=x,y
for j in range(4):
 u=uni(ics,uni(cs,X+Y)-uni(cs,X));X,Y=u,tr(u-X-Y)
 print('iter',j+1,flush=True)
A=X-x;B=Y-y
print('V5 CHM',tr(A,5),tr(B,5),flush=True)
# line Y=-i X, same branch as physical y=+i x
U,t=ring('t',QQ_I);ii=QQ_I.convert(s.I)
def u(p,n=N):return U.from_dict({m:c for m,c in p.items() if m[0]<=n})
def ev(p,g,n=N):
 powers=[U.one]
 for j in range(n):powers.append(u(powers[-1]*g,n))
 return u(sum((QQ_I.convert(c)*t**a*powers[b] for (a,b),c in p.items() if a+b<=n),U.zero),n)
def compose(p,g,n=N):
 out=U.zero
 for j in range(n,-1,-1):out=u(out*g,n)+p.get((j,),0)
 return out
g=-ii*t
for j in range(2,N-3):
 n=j+4;a=ev(A,g,n);b=ev(B,g,n);err=(b-compose(g,t+a,n)+g).get((n,),0)
 g1=g+t**j;aa=ev(A,g1,n);bb=ev(B,g1,n);resp=(bb-compose(g1,t+aa,n)+g1).get((n,),0)-err
 g-=err/resp*t**j
 assert u(ev(B,g,n)-compose(g,t+ev(A,g,n),n)+g,n)==0
 print('graph',j,g.get((j,),0),'response',resp,flush=True)
a=ev(A,g,9);print('restricted increment',a,flush=True)
ac=U.from_dict({(j-5,):c for (j,),c in a.items()});c0=ac[(0,)];rec=U.one/c0;d=1-ac/c0;power=U.one
for j in range(1,5):power=u(power*d,4);rec+=power/c0
print('index',-rec.get((4,),0),'iterative residue',QQ_I.convert(QQ(5,2))+rec.get((4,),0))
