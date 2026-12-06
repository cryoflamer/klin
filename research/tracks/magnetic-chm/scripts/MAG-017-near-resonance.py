"""MAG-017: exact low-block tests of A2=alpha*S^4+beta*S^6+delta*S^8.
Arguments: beta delta, optional --grid for a compatible pair.
Derived from MAG-014; the degree and the accepted lower gauge are unchanged.
"""
from sympy.polys.rings import ring
from sympy import QQ
from math import factorial
import sympy as sp
import sys
from fractions import Fraction
beta_arg=Fraction(sys.argv[1]) if len(sys.argv)>1 else Fraction(-39487,28868400)
beta=QQ(beta_arg.numerator,beta_arg.denominator)
delta_arg=Fraction(sys.argv[2]) if len(sys.argv)>2 else Fraction(0)
delta=QQ(delta_arg.numerator,delta_arg.denominator)
R,x=ring('x',QQ); N=20
def tr(p,n=N):return R.from_dict({ij:c for ij,c in R(p).items() if ij[0]<=n})
def mul(a,b):return tr(a*b)
def uni(cs,a):
 p=R.zero
 for c in reversed(cs):p=mul(p,a)+c
 return p
def coeff(a):return [a.get((i,),0) for i in range(N+1)]
def co(a,b):return uni(coeff(a),b)
def iv(a):
 c=a.get((0,),0);assert c
 return uni([(-1)**i/c for i in range(N+1)],(a-c)/c)
def integ(a):return R.from_dict({(i+1,):c/(i+1) for (i,),c in a.items() if i<N})
def ev(a):return R.from_dict({ij:c for ij,c in a.items() if ij[0]%2==0})
def od(a):return a-ev(a)
def rev(a):
 p=x
 for _ in range(N):p=tr(x-(co(a,p)-p))
 return p
C=sum(QQ((-1)**j,3**j*factorial(2*j))*x**(2*j) for j in range(N//2+1))
S=sum(QQ((-1)**j,3**j*factorial(2*j+1))*x**(2*j+1) for j in range(N//2))
T=C-1+S; B=C-S/3; D=1-C-S/3; V2=-2*S/9
A=tr(-QQ(13,1296)*S**4+beta*S**6+delta*S**8);H=tr(1-mul(D,iv(B))-2*integ(A));Hp=H.diff(x);Hpp=Hp.diff(x)
M=mul((T-1)/3,iv(B**2)); NN=tr(-iv(6*B**2)-(T-1)**2*iv(18*B**4)); O=-mul(M,NN)
K=tr(Hp**2-H*Hpp); C0=tr(-A*Hp/3+K/6-(2*A*M+NN)/3); P=tr(C0+D*mul(A.diff(x),iv(B))); Fe=3*integ(od(P)); ratio=mul(D,iv(B))
RR=tr((-Hp-3*M)*C0+(K-2*NN)*A+(H*K.diff(x)-Hp*K)/6-O+4*ratio*C0.diff(x)+4*mul(V2,iv(B))*A.diff(x)+2*D**2*mul(iv(B),mul(A.diff(x),iv(B)).diff(x)))
op=lambda F:tr((4*Hp/3+2*M)*F.diff(x)-2*Hpp*F-4*ratio*F.diff(x).diff(x)/3)
forcing=-QQ(3,2)*od(RR+op(Fe));He=ev(H)
Lop=lambda F:tr(2*(He-1)*F.diff(x).diff(x)-He.diff(x)*F.diff(x)-3*He.diff(x).diff(x)*F)
W=x**3/36
for n in range(5,15,2): W+=(forcing-Lop(W)).get((n,),0)/Lop(x**n).get((n,),0)*x**n
A3=ev(tr(P-(Fe+W).diff(x)/3,12)); A4=ev(tr((RR+op(Fe+W))/4,12))
print('A3',tr(A3,6),'A4',tr(A4,6),flush=True)
Ti=rev(T); b=co(integ(iv(H)),Ti); d=co(mul(Fe+W,iv(H)),Ti)
B0,A0=sp.symbols('B0 A0', nonzero=True); y=sp.symbols('y'); cc=sp.symbols('c1:5'); z=sum(cc[i-1]*y**i for i in range(1,5)); vv=sp.Poly(sp.expand(B0*z-A0*z*z/6-B0*z**3/18+A0*z**4/216),y)
sol={}
for i in range(1,5):sol[cc[i-1]]=sp.factor(sp.solve(vv.coeff_monomial(y**i).subs(sol)-int(i==1),cc[i-1])[0])
z=z.subs(sol); c2=sp.Poly(sp.expand(z*z),y);c4=sp.Poly(sp.expand(z**4),y)
ratio54=sp.factor(c4.coeff_monomial(y**5)/c4.coeff_monomial(y**4)); D5=sp.factor(B0**2*(c2.coeff_monomial(y**5)-ratio54*c2.coeff_monomial(y**4)))
print('ratio54',ratio54,'d5/d',D5,flush=True)
P2,u,v=ring('u,v',QQ); DEG=14
def tt(p,n=DEG):return P2.from_dict({ij:c for ij,c in P2(p).items() if sum(ij)<=n})
def mm(a,b):return tt(a*b)
def un(cs,a):
 p=P2.zero
 for c in reversed(cs):p=mm(p,a)+c
 return p
def lift(a,z):return un(coeff(a)[:DEG+1],z)
def root(a):return un([QQ.convert(sp.binomial(sp.Rational(1,2),i)) for i in range(DEG+1)],a-1)
def layer(a,k):return R.from_dict({(j,):c for (i,j),c in a.items() if i==k})
Bhat=root(1-2*u/3-u*u/3)
ang=v
for _ in range(DEG):ang=tt(ang+v-((1-u)*(lift(C,ang)-1)+Bhat*lift(S,ang)))
Q=tt(lift(b,u)+u*u*lift(A,ang)+u**3*lift(A3-QQ(1,9),ang)+u**4*lift(A4-QQ(1,36),ang))
d3=mul(-co(M,Ti),d)
num,den=sp.fraction(D5); Bs=1-2*x/3-x*x/3
def alg(p):
 out=R.zero
 for (ia,ib),c in sp.Poly(p,A0,B0).terms():
  assert ib%2==0
  out+=QQ.convert(c)*tr((1-x)**ia*Bs**(ib//2))
 return tr(out)
d5=mul(d,mul(alg(num),iv(alg(den))))
bb=lift(b,v); L=root(1-2*(u+v)/3-(u-v)**2/3)
r=tt(bb+u*u*lift(d,v)+u**3*lift(d3,v)+u**5*lift(d5,v))
bi=rev(b); jj=co(mul(co(B,Ti),b.diff(x)),bi)
def E(q,r):return tt(L*tt(q.diff(u)*r.diff(v)-q.diff(v)*r.diff(u))-lift(jj,tt(q+r)))
E0=E(Q,r)
for k in range(4):assert not tr(layer(E0,k),8), (k,tr(layer(E0,k),8))
Q=P2.from_dict({ij:c for ij,c in Q.items() if ij[0]<=4}); e=E(Q,r); a5=mul(-layer(e,4)/5,iv(mul(co(B,Ti),b.diff(x))))
Q+=u**5*lift(a5,v)
V=tt((1-u)*(lift(C,v)-1)+Bhat*lift(S,v))
def subst_v(q):
 powers=[P2.one]
 for j in range(DEG): powers.append(mm(powers[-1],V))
 return tt(sum((c*u**i*powers[j] for (i,j),c in q.items()),P2.zero))
A5base=layer(subst_v(Q),5); F4e=5*integ(od(A5base))
print('F4e',tr(F4e,8),flush=True)
d4=co(mul(F4e,iv(H)),Ti); d5new=tr(d5-2*mul(co(M,Ti),d4)); r=tt(r+u**4*lift(d4,v)+u**5*lift(d5new-d5,v));Q=P2.from_dict({ij:c for ij,c in Q.items() if ij[0]<=4}); e=E(Q,r); a5=mul(-layer(e,4)/5,iv(mul(co(B,Ti),b.diff(x)))); Q+=u**5*lift(a5,v)
assert not tr(od(layer(subst_v(Q),5)),7)
e=E(Q,r);a6=mul(-layer(e,5)/6,iv(mul(co(B,Ti),b.diff(x))));Q+=u**6*lift(a6,v)
A6base=layer(subst_v(Q),6); G4=-QQ(5,3)*od(6*A6base);print('G4',tr(G4,5),flush=True)
L4=lambda F:tr(2*(He-1)*F.diff(x).diff(x)-3*He.diff(x)*F.diff(x)-5*He.diff(x).diff(x)*F)
W3=G4.get((3,),0)/L4(x**3).get((3,),0)
defect=(G4-L4(W3*x**3)).get((5,),0)
print('W3',W3,'resonance defect',defect,flush=True)

# Common Euler coordinate and exact coefficients of the two physical RHS.
chi=integ(mul(iv(1+x*x/9),sum(QQ.convert(sp.binomial(-sp.Rational(1,2),i))*x**(2*i)/36**i for i in range(9))))
def euler_rhs(G):
    inte=integ(mul(chi.diff(x),co(G,chi)))
    return -9*mul(chi.diff(x),R.from_dict({(i-1,):c for (i,),c in inte.items() if i>0}))
BB2=euler_rhs(forcing); BB4=euler_rhs(G4)
for kk, bk in [(2,BB2),(4,BB4)]:
    print('adapted B',kk,[(j,bk.get((j,),0)) for j in (kk-1,kk+1,kk+3)],flush=True)
assert BB2.get((3,),0)==0
assert BB2.get((5,),0)==QQ(977,12960)+12*beta
assert BB4.get((3,),0)==QQ(683,7776)+20*beta
assert defect==QQ(39487,1049760)+QQ(55,2)*beta-QQ(448,9)*delta
assert BB4.get((5,),0)==-QQ(3,2)*defect
assert BB4.get((3,),0)-QQ(5,3)*BB2.get((5,),0)==-QQ(49,1296)
if '--grid' in sys.argv:
 assert not defect
 def layers_for(W4):
  dn=co(mul(F4e+W4,iv(H)),Ti)
  gn=tr(d5-2*mul(co(M,Ti),dn)); rn=tt(bb+u*u*lift(d,v)+u**3*lift(d3,v)+u**4*lift(dn,v)+u**5*lift(gn,v))
  q=P2.from_dict({ij:c for ij,c in Q.items() if ij[0]<=4})
  jinv=iv(mul(co(B,Ti),b.diff(x)))
  for n in (4,5):
   an=mul(-layer(E(q,rn),n)/(n+1),jinv);q+=u**(n+1)*lift(an,v)
  return q,dn,gn
 q0,dn0,gn0=layers_for(W3*x**3)
 q1,dn1,gn1=layers_for(W3*x**3+x**5)
 def gap(q,dn,i,j):return q.get((i,j),0)-dn.get((i,),0)
 base=gap(q0,dn0,5,4); slope=gap(q1,dn1,5,4)-base
 w5=-base/slope
 print('w5 from mixed u5v4',w5,'slope',slope)
 W4=W3*x**3+w5*x**5
 W4+=(G4-L4(W4)).get((7,),0)/L4(x**7).get((7,),0)*x**7
 qf,df,gf=layers_for(W4)
 print('W4 through x7',W4)
 for j,dj in [(2,d),(3,d3),(4,df),(5,gf)]:
  assert all(gap(qf,dj,i,j)==0 for i in range(7))
 for j in (5,6):
  aj=layer(subst_v(qf),j);print('A'+str(j),tr(aj,4),'odd through 7',tr(od(aj),7));assert not tr(od(aj),7)
 assert not tr(G4-L4(W4),7)
 print('full mixed grid PASS')
