import mpmath as m
import sympy as s
m.mp.dps=55
h=1/m.sqrt(2);c=4/(3*h)

def T(t):return m.cos(t)-1+2*h*m.sin(t)
def Tp(t):return -m.sin(t)+2*h*m.cos(t)
def D(t):return 1-m.cos(t)-h*m.sin(t)
def K(t):return m.mpf(7)/8*m.sin(t)**4
def Hgeom(t):return m.sqrt(2)*(2*m.cos(t)-1)/Tp(t)
def H(t):return Hgeom(t)-7*m.sqrt(2)/8*(3*t/8-m.sin(2*t)/4+m.sin(4*t)/32)
def f(t):return m.quad(lambda z:1/H(z),[0,t])
def theta(v):return m.atan(m.sqrt(2))-m.acos((1+v)/m.sqrt(3))
def b(v):return m.sqrt(2)*f(theta(v))
def bp(v):
 t=theta(v);return m.sqrt(2)/(H(t)*Tp(t))
def A(v):return (1-v)/2
def B(v):return m.sqrt(m.mpf(3)/4-v-A(v)**2)
def X(v,t):return A(v)*m.cos(t)+B(v)*m.sin(t)
def Y(v,t):return -B(v)*m.cos(t)+A(v)*m.sin(t)
def w(v,t):return c*(m.mpf(3)/4-v)*m.sin(t)
def V(v,t):return v+2*X(v,t)-1
def W(v,t):
 u=V(v,t);return c*(B(u)*(1-X(v,t))+A(u)*Y(v,t))
terms=[(3,2,m.mpf(1)/24),(4,2,m.mpf(109)/576),(2,4,m.mpf(7)/64),(5,2,m.mpf(3599)/5760)]
def qpoly(v,w):return sum(a*v**i*w**j for i,j,a in terms)
def grad(v,w):return (bp(v)+sum(a*i*v**(i-1)*w**j for i,j,a in terms),sum(a*j*v**i*w**(j-1) for i,j,a in terms))
def qgr(v,t):
 u,z=grad(v,w(v,t));return u+z*m.diff(lambda v:w(v,t),v),z*m.diff(lambda t:w(v,t),t)
def rgr(v,t):
 u,z=grad(V(v,t),W(v,t));return tuple(u*m.diff(F,i)+z*m.diff(G,i) for F,G,i in [(lambda v:V(v,t),lambda v:W(v,t),v),(lambda t:V(v,t),lambda t:W(v,t),t)])
def J(v,t):
 qv,qt=qgr(v,t);rv,rt=rgr(v,t);return 2*h*(rt*qv-rv*qt)
def bracket(v,t):
 qv,qt=qgr(v,t);rv,rt=rgr(v,t);return 2*h*((rt+qt)*m.diff(lambda v:J(v,t),v)-(rv+qv)*m.diff(lambda t:J(v,t),t))

t=s.symbols('t',real=True);hg=s.sqrt(2)*(2*s.cos(t)-1)/(-s.sin(t)+s.sqrt(2)*s.cos(t));hh=hg-7*s.sqrt(2)/8*(3*t/8-s.sin(2*t)/4+s.sin(4*t)/32)
series=s.series(hh,t,0,7).removeO().expand();expected=1+s.sqrt(2)*t/2+s.sqrt(2)*t**3/6+t**4/8-11*s.sqrt(2)*t**5/240+t**6/6
assert s.simplify(series-expected)==0
print('h series',series)
print('versions',s.__version__,m.__version__)
max_axis=max_der=max_K=max_even=m.mpf(0)
for a in ['-.12','-.06','-.02','0','.02','.06','.12']:
 t=m.mpf(a);z=m.mpf(0);qv,qt=qgr(z,t);rv,rt=rgr(z,t)
 j=2/H(t);jp=-m.sqrt(2)*m.diff(H,t)/H(t)
 max_axis=max(max_axis,abs(J(z,t)-j));max_der=max(max_der,abs(m.diff(lambda v:J(v,t),z)-jp*(rv+qv)))
 max_K=max(max_K,abs(m.diff(lambda v:qgr(v,t)[0],z)-K(t)))
 max_even=max(max_even,abs((H(t)+H(-t))/2-(1+(m.cos(t)-1)**2/(3*m.cos(t)**2-1))))
 print('axis',a,'bracket',m.nstr(bracket(z,t),8))
print('max axis errors',*[m.nstr(z,8) for z in [max_axis,max_der,max_K,max_even]])
assert max(max_axis,max_der,max_K,max_even)<m.mpf('1e-48')
for e in ['.04','.02','.01','.005']:
 v=m.mpf(e);t=2*v;E=bracket(v,t)
 print('interior',e,m.nstr(E,16),'E/e^6',m.nstr(E/v**6,12))
 assert abs(E)>m.mpf('1e-40')
