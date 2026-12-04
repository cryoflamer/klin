import sympy as s
from sympy.polys.rings import ring
from sympy import QQ
r,x,y=ring('x,y',QQ);N=7
Q=QQ

def tr(p,n=N):return r.from_dict({m:c for m,c in p.items() if sum(m)<=n})
def mul(a,b):return tr(a*b)
def pw(a,n):
 p=r.one
 for _ in range(n):p=mul(p,a)
 return p
def comp(poly,a,b):
 aa=[pw(a,i) for i in range(N+1)];bb=[pw(b,i) for i in range(N+1)]
 return sum((c*mul(aa[i],bb[j]) for (i,j),c in poly.items()),r.zero)
def uni(cs,a):return sum((c*pw(a,i) for i,c in enumerate(cs)),r.zero)
S=x-y+x*x+y*y/2;A=(1+S)/2
t=s.symbols('t');co=s.Poly(s.series(s.sqrt(1+t-t*t/2),t,0,N+1).removeO(),t)
b=uni([Q.convert(co.nth(i)) for i in range(N+1)],S)
v=-S;w=tr(Q(4,3)*(b*(Q(1,2)+x)+A*(y-1)))
ac={2:[0,-1],3:[-Q(1,6),-Q(1,2)],4:[Q(1,16),Q(1,8),Q(1,16)],5:[-Q(1,480),-Q(7,48),-Q(17,96)],6:[Q(7,640),-Q(95,384),Q(7,384),Q(499,1920)],7:[-Q(3749,26880),Q(4987,3840),-Q(1405,768),Q(2299,1280)]}
bc={2:[0,0],3:[Q(1,6),0],4:[Q(1,16),0,0],5:[Q(3,32),Q(1,24),0],6:[Q(53,640),Q(109,576),Q(7,64),0],7:[Q(827,8960),Q(3599,5760),0,0]}
p=y+sum((c*x**(2*i)*y**(n-2*i) for n,cs in ac.items() for i,c in enumerate(cs)),r.zero)
q=v+sum((c*mul(pw(w,2*i),pw(v,n-2*i)) for n,cs in bc.items() for i,c in enumerate(cs)),r.zero)
f=[0,2,-1,Q(2,3),-Q(5,6),Q(11,15),-Q(49,90),Q(7,45)]
# I_B from exact reflection matrix, with Y=h(y-1).
inv_s=uni([Q(4,3)*(-Q(4,3))**i for i in range(N+1)],S)
c=mul(tr(A*A-b*b/2),inv_s);d=mul(tr(A*b),inv_s)
xi=tr(c*(x+Q(1,2))-d*(y-1)-Q(1,2));yi=tr(-2*d*(x+Q(1,2))-c*(y-1)+1)
checks={
'jacobian_through_6':tr(p.diff(x)*q.diff(y)-p.diff(y)*q.diff(x),6)-1,
'I_A_p':comp(p,-x,y)-p,
'I_A_q_code':tr(q+comp(q,-x,y)-uni(f,p)),
'I_B_q':comp(q,xi,yi)-q,
'I_B_p_code':tr(uni(f,(p+comp(p,xi,yi))/2)-q),
}
print('sympy',s.__version__)
for k,value in checks.items():print(k,value);assert not value
# q=0 on s=3/4 follows from the exact v factor, independent of truncation.
assert all(not cs[-1] for n,cs in bc.items() if n%2==0)
# normalized code in (a,b)=(sqrt(2)*p,q/sqrt(2)); normalized inverse derivative even part.
z=s.symbols('z');fn=sum(s.Rational(str(c))*z**i/2**(s.Rational(i+1,2)) for i,c in enumerate(f))
print('normalized code',fn)
hi=s.series(1/s.diff(fn,z),z,0,7).removeO().expand();print('even inverse derivative',s.expand((hi+hi.subs(z,-z))/2))
