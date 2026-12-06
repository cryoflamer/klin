from sympy.polys.rings import ring
from sympy import QQ
from math import factorial
R,x=ring('x',QQ); N=16

def tr(p,n=N):return R.from_dict({ij:c for ij,c in R(p).items() if ij[0]<=n})
def mul(a,b):return tr(a*b)
def uni(cs,a):
 p=R.zero
 for c in reversed(cs):p=mul(p,a)+c
 return p
def iv(a):
 c=a.get((0,),0);assert c
 return uni([(-1)**i/c for i in range(N+1)],(a-c)/c)
def integ(a):return R.from_dict({(i+1,):c/(i+1) for (i,),c in a.items() if i<N})
def ev(a):return R.from_dict({ij:c for ij,c in a.items() if ij[0]%2==0})
def od(a):return a-ev(a)
def calc(A):
 C=sum(QQ((-1)**j,3**j*factorial(2*j))*x**(2*j) for j in range(N//2+1))
 S=sum(QQ((-1)**j,3**j*factorial(2*j+1))*x**(2*j+1) for j in range(N//2))
 T=C-1+S; B=C-S/3; D=1-C-S/3; d2=-2*S/9
 A=tr(A(S));H=tr(1-mul(D,iv(B))-2*integ(A));Hp=H.diff(x);Hpp=Hp.diff(x)
 M=mul((T-1)/3,iv(B**2)); NN=tr(-iv(6*B**2)-(T-1)**2*iv(18*B**4)); O=-mul(M,NN)
 K=tr(Hp**2-H*Hpp)
 C0=tr(-A*Hp/3+K/6-(2*A*M+NN)/3)
 P=tr(C0+D*mul(A.diff(x),iv(B)))
 Fe=3*integ(od(P))
 ratio=mul(D,iv(B))
 RR=tr((-Hp-3*M)*C0+(K-2*NN)*A+(H*K.diff(x)-Hp*K)/6-O+4*ratio*C0.diff(x)+4*mul(d2,iv(B))*A.diff(x)+2*D**2*mul(iv(B),mul(A.diff(x),iv(B)).diff(x)))
 op=lambda F:tr((4*Hp/3+2*M)*F.diff(x)-2*Hpp*F-4*ratio*F.diff(x).diff(x)/3)
 forcing=-QQ(3,2)*od(RR+op(Fe));He=ev(H)
 Lop=lambda F:tr(2*(He-1)*F.diff(x).diff(x)-He.diff(x)*F.diff(x)-3*He.diff(x).diff(x)*F)
 print('A',tr(A,8),'H',tr(H,8),'P',tr(P,6),'Fe',tr(Fe,6))
 print('forcing',tr(forcing,9),'Rodd',tr(od(RR),7))
 print('indicial',tr(Lop(x**3),7))
 return (A,H,T,B,D,M,NN,P,Fe,RR,op,forcing,Lop)
if __name__=='__main__':
 *_,forcing,Lop=calc(lambda S:-QQ(13,1296)*S**4)
 assert forcing.get((1,),0)==0 and forcing.get((3,),0)==0
 F=x**3/36
 for n in (5,7,9,11):
  coef=Lop(x**n).get((n,)); F+=(forcing-Lop(F)).get((n,),0)/coef*x**n
 print('Fodd',F,'residual',tr(forcing-Lop(F),11)); assert tr(forcing-Lop(F),11)==0
 print('previous F5', -QQ(23,6480),'new',F.get((5,),0))
 A,H,T,B,D,M,NN,P,Fe,RR,op,forcing,Lop=calc(lambda S:-QQ(13,1296)*S**4)
 A3=tr(P-(Fe+F).diff(x)/3,8); A4=tr((RR+op(Fe+F))/4,8)
 print('A3',A3,'A4',A4)
 print('A4 check',A4.get((2,),0),'expected',QQ(-5,432));assert A4.get((0,),0)==QQ(1,36);assert A4.get((2,),0)==QQ(-5,432)
 assert not od(A4)
 *_,g0,L0=calc(lambda S:R.zero)
 *_,g1,L1=calc(lambda S:S**4)
 slope=(g1-g0).get((3,),0)
 print('resonance forcing at alpha=0',g0.get((3,),0),'slope',slope,'zero',-g0.get((3,),0)/slope)
 assert -g0.get((3,),0)/slope==-QQ(13,1296)
 dT=mul(Fe+F,iv(H));d3=dT.get((3,),0);d4=(dT-d3*T**3).get((4,),0)
 print('d3,d4',d3,d4); assert d3==QQ(1,36) and d4==QQ(1,144)
 import sympy as s
 u,bp,a,c,e,d,dp,g,gp,ap,Mm,Nn,Oo,J,Js,Jss,Jsss=s.symbols('u bp a c e d dp g gp ap M N O J Js Jss Jsss')
 det=(1+2*u*a+3*u**2*c+4*u**3*e)*(bp+u**2*dp+u**3*gp)-(u**2*ap)*(2*u*d)
 lhs=s.expand((1+Mm*u+Nn*u**2+Oo*u**3)*det/bp).coeff(u,3)*J
 rhs=Js*(c+g)+Jss*(a+d)+Jsss/6
 derived=s.solve(lhs-rhs,e)[0]*4
 expected=(Js*(c+g)+Jss*(a+d)+Jsss/6)/J-3*Mm*c-2*Nn*a-Oo-(2*a+Mm)*dp/bp-gp/bp+2*ap*d/bp
 assert s.expand(derived-expected)==0
 print('direct cubic residual identity PASS')
