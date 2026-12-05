import sympy as s
from sympy.polys.rings import ring
from sympy import QQ,QQ_I
N=15
R,x,y=ring('x,y',QQ)
def tr(p,n=N):return R.from_dict({m:c for m,c in p.items() if sum(m)<=n})
def mul(a,b):return tr(a*b)
def uni(cs,a):
 p=R.zero
 for c in reversed(cs):p=mul(p,a)+c
 return p
t=s.symbols('t');S=t+s.Rational(3,4)
c=(S+s.Rational(1,4))**2/(2*S)-1
k=(S+s.Rational(1,4))*s.sqrt((4*S-(S+s.Rational(1,4))**2)/2)/S
cs=[]
for f in (c,k):
 p=s.Poly(s.series(f,t,0,N+1).removeO(),t);cs.append([QQ.convert(p.nth(j)) for j in range(N+1)])
X,Y=x,y
for j in range(4):
 d=tr(-X-Y+X*X+Y*Y/2);C=uni(cs[0],d);K=uni(cs[1],d)
 X,Y=tr(mul(C,QQ(1,2)-X)+mul(K,1-Y)/2-QQ(1,2)),tr(-mul(K,QQ(1,2)-X)+mul(C,1-Y)+1)
 print('iteration',j+1,flush=True)
A=X-x;B=Y-y
print('V5',tr(A,5),tr(B,5),flush=True)
# compare with known exact jet
U,t=ring('t',QQ_I);ii=QQ_I.imag_unit if hasattr(QQ_I,'imag_unit') else QQ_I.convert(s.I)
print('i',ii)
def u(p,n=N):return U.from_dict({m:c for m,c in p.items() if m[0]<=n})
def ev(p,g,n=N):
 powers=[U.one]
 for j in range(n):powers.append(u(powers[-1]*g,n))
 return u(sum((QQ_I.convert(c)*t**a*powers[b] for (a,b),c in p.items() if a+b<=n),U.zero),n)
def compose(p,g,n=N):
 out=U.zero
 for j in range(n,-1,-1):out=u(out*g,n)+p.get((j,),0)
 return out
g=ii*t
for j in range(2,N-3):
 n=j+4
 a=ev(A,g,n);b=ev(B,g,n)
 err=(b-compose(g,t+a,n)+g).get((n,),0)
 # use exact response
 g1=g+t**j;aa=ev(A,g1,n);bb=ev(B,g1,n)
 resp=(bb-compose(g1,t+aa,n)+g1).get((n,),0)-err
 g-=err/resp*t**j
 assert u(ev(B,g,n)-compose(g,t+ev(A,g,n),n)+g,n)==0
 print('graph',j,g.get((j,),0),'response',resp,flush=True)
a=ev(A,g,9);print('restricted increment',a,flush=True)
# fixed point index res 1/(t-T(t)) = - coeff t^4 in reciprocal a/t^5
ac=U.from_dict({(j-5,):c for (j,),c in a.items()});c0=ac[(0,)];rec=U.one/c0;d=1-ac/c0;power=U.one
for j in range(1,5):power=u(power*d,4);rec+=power/c0
print('index',-rec.get((4,),0),'iterative residue',QQ_I.convert(QQ(5,2))+rec.get((4,),0))
