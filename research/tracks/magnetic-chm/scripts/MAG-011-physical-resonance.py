import sympy as s
from sympy.polys.rings import ring
from sympy import QQ
R,u,v=ring('u,v',QQ);N=8
def tr(p,n=N):return R.from_dict({ij:c for ij,c in R(p).items() if sum(ij)<=n})
def hom(p,n):return R.from_dict({ij:c for ij,c in R(p).items() if sum(ij)==n})
def mul(a,b):return tr(a*b)
def pw(a,n):
 p=R.one
 for _ in range(n):p=mul(p,a)
 return p
def uni(cs,a):
 p=R.zero
 for c in reversed(cs):p=mul(p,a)+c
 return p
def root(a):return uni([QQ.convert(s.binomial(s.Rational(1,2),i)) for i in range(N+1)],a-1)
def inv(a):
 c=a.get((0,0));return uni([(-1)**i/c for i in range(N+1)],(a-c)/c)
def sw(a):return R.from_dict({(j,i):c for (i,j),c in a.items()})
def mono(a):return [a.get((i,0),0) for i in range(N+1)]
def comp(p,a,b):
 aa=[pw(a,i) for i in range(N+1)];bb=[pw(b,i) for i in range(N+1)];return sum((c*mul(aa[i],bb[j]) for (i,j),c in p.items()),R.zero)
h2=QQ(3,4);L=root(1-QQ(2,3)*(u+v)-QQ(1,3)*(u-v)**2);B=root(1-QQ(2,3)*u-QQ(1,3)*u*u);A=(1-u)/2;X=(1+v-u)/2
w=tr(QQ(3,2)*(B*X-A*L));assert tr(w,1)==v
def residual(q,n):
 b=mono(q); S=q+sw(q);z=S
 for _ in range(n+1):z=tr(S-(uni(b,z)-z),n)
 J=tr(q.diff(u)*sw(q.diff(u))-q.diff(v)*sw(q.diff(v)),n)
 return tr(L*J-root(1-QQ(2,3)*z-QQ(1,3)*z*z)*uni([i*b[i] for i in range(1,N+1)],z),n)
q=u
for n in range(2,8):
 bs=[u**(n-2*j)*pw(w,2*j) for j in range(n//2+1) if n-2*j>=2]
 old=hom(residual(q,n-1),n-1)
 cols=[]
 for p in bs:
  d=hom(p,n).diff(u); col=d+sw(d)-n*p.get((n,0),0)*(u+v)**(n-1);cols.append(col)
 M=s.Matrix(n,len(bs),lambda i,j:cols[j].get((n-1-i,i),0));rhs=s.Matrix([-old.get((n-1-i,i),0) for i in range(n)])
 print('n',n,'old',old,'rank',M.rank(),flush=True)
 try:
  sol,params=M.gauss_jordan_solve(rhs)
 except ValueError:
  assert n==7
  break
 print('sol',sol.T,flush=True)
 sol=sol.subs({t:0 for t in params});q=tr(q+sum((QQ.convert(c)*p for c,p in zip(sol,bs)),R.zero));assert not residual(q,n-1)
 print('axis',mono(q),'q',tr(q,n),flush=True)
qbase=q
assert not residual(qbase,5)
Ainv=inv(B); Aint=R.from_dict({(i+1,0):c/(i+1) for (i,j),c in Ainv.items() if j==0 and i<N})
beta=tr(u-1+2*mul((A*A-h2*B*B)*X+2*h2*A*B*L,inv(1-u)))
assert tr(beta,1)==-v
assert comp(beta,u,beta)==v
def reverse(cs):
 p=u
 for _ in range(N):p=tr(u-(uni(cs,p)-p))
 return mono(p)
def pair_comp(p,q,x,y):return comp(p,x,y),comp(q,x,y)
def repeat4(p,q):
 x,y=u,v
 for _ in range(4):x,y=pair_comp(p,q,x,y)
 return x,y
phys=repeat4(v,sw(beta))
def test(t):
 q=tr(qbase+t*(u**6/15+u**4*pw(w,2)+u**2*pw(w,4)))
 e=hom(residual(q,6),6); print('t',t,'E6',e,flush=True)
 b7=e.get((5,1),0)/42;q+=b7*u**7
 e=hom(residual(q,6),6);print('b7',b7,'remaining',e,flush=True)
 q-=e.get((4,2),0)/5*u**5*pw(w,2)
 assert hom(residual(q,6),6)==-(13+1296*t)/729*u**3*v**3
 print('E6 corrected',hom(residual(q,6),6),flush=True)
 b=mono(q); binv=reverse(b); tc=mono(uni(mono(Aint),uni(binv,u)))
 f=reverse(tc)
 U=uni(tc,q); W=uni(tc,q+sw(q))-U
 assert tr(U,1)==u and tr(W,1)==v
 V=uni(tc,uni(f,u+v)-uni(f,u)); K=V-u-v
 target=repeat4(V,K)
 d1=tr(comp(U,*phys)-comp(target[0],U,W),7); d2=tr(comp(W,*phys)-comp(target[1],U,W),7)
 print('difference return',d1,d2,flush=True)
 assert not tr(d1,6) and not tr(d2,6)
 H=R.from_dict({(i,j+1):c/(j+1) for (i,j),c in d1.items()})
 assert H.diff(u)==-d2
 assert H==(13+1296*t)/2916*u**4*v**4
 print('H8',H,'f6',f[6],'f7',f[7],flush=True)
 return H,q,f
h0,q0,f0=test(QQ(0));h1,q1,f1=test(QQ(1));t=-h0.get((4,4),0)/(h1-h0).get((4,4),0);print('root',t);ha,qa,fa=test(t);assert not ha
assert t==-QQ(13,1296) and mono(qa)[6]==QQ(43,2160)
print('version',s.__version__)
h2test,_,_=test(QQ(2));assert h2test==2*h1-h0
C=uni([QQ((-1)**(i//2),3**(i//2)*int(s.factorial(i))) if i%2==0 else QQ.zero for i in range(N+1)],u)
he=tr(1+mul((C-1)*(2*C-1),inv(4*C*C-1)),6)
for f in (f0,f1,fa):
 fp=uni([i*f[i] for i in range(1,N+1)],u);hf=inv(fp);assert tr((hf+comp(hf,-u,v))/2,6)==he
print('even reciprocal derivative through degree 6:',he)
assert f1[6]-f0[6]==QQ(1,15)
assert f1[7]-f0[7]==-QQ(4,105)
assert (h1-h0).get((4,4),0)==QQ(4,9)
for q,f,degree in [(q0,f0,6),(qa,fa,7)]:
 tc=reverse(f); U=uni(tc,q); W=uni(tc,q+sw(q))-U
 assert not tr(comp(U,u,beta)-U,degree)
 assert not tr(comp(W,u,beta)+W,degree)
 Ua=uni(tc,uni(f,U+W)-uni(f,U))
 assert not tr(sw(U)-Ua,degree)
 assert not tr(sw(W)-(U+W-Ua),degree)
print('accepted chart reversors and axis code checks PASS')
