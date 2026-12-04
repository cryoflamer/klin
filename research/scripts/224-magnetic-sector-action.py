import mpmath as m
m.mp.dps=65
rho=m.sqrt(3)/2; b=1/(2*rho); c=m.sqrt(1-b*b); k=b/c
f=lambda x:3*x/4+m.atanh(m.sin(x))/2-m.atanh(m.sqrt(3)*m.tan(x/2))/(2*m.sqrt(3))
def fp(x):
 C=m.cos(x);return (3*C*C-1)/(2*C*(2*C-1))
def fi(v):
 x=v
 for _ in range(7):x-=(f(x)-v)/fp(x)
 return x
g=lambda y:m.sin(y)+k*(1-m.cos(y)); gp=lambda y:m.cos(y)+k*m.sin(y)
gi=lambda v:m.asin((v-k)/m.sqrt(1+k*k))+m.atan(k)
def flat(t,x):
 y=gi((b-t)/(c*fp(x)));return f(x)*gp(y),y
def unflat(z):
 p,y=z;x=fi(p/gp(y));return b-c*fp(x)*g(y),x
def center(t,x):return (1-rho*t-1j*rho*m.sqrt(1-t*t))*m.exp(1j*x)
def F(z):
 t,x=unflat(z);w=1-center(t,x);tn=(1+rho*rho-abs(w)**2)/(2*rho);phi=m.arg(w)-m.atan2(rho*m.sqrt(1-tn*tn),1-rho*tn);return flat(tn,phi)
def G(z):
 p,y=z;q=fi(p)+y;P=f(q)-p;return P,fi(P)-q
def C0(z):
 t,x=unflat(z);j=x*(b-t)/c;lam=m.exp(-m.mpf(7)/16*j**3);return flat(b+(t-b)/lam,x*lam)
def C(z):
 p,y=z;lam=m.exp(-m.mpf(7)/16*(p*y)**3);return p*lam,y/lam
def four(M,z):
 for _ in range(4):z=M(z)
 return z
def norm(z):return m.sqrt(sum(v*v for v in z))
# actual geometry: sector area by boundary integral. Boundary t along curved rays cancels in pairs.
def area(t,x):
 def Z(s,q):return center(s,q)
 return m.quad(lambda q:m.im(m.conj(Z(t,q))*m.diff(lambda u:Z(t,u),q)),[0,x])/2-m.quad(lambda q:m.im(m.conj(Z(b,q))*m.diff(lambda u:Z(b,u),q)),[0,x])/2
print('area checks')
for x,j in [(m.mpf('.08'),m.mpf('.03')),(-m.mpf('.07'),m.mpf('.04')),(m.mpf('.09'),-m.mpf('.05'))]:
 t=b-c*j; z=flat(t,x);z1=C0(z);t1,x1=unflat(z1)
 print(m.nstr(area(t,x)-rho*c*x*j,8),m.nstr(x1*(b-t1)/c-x*j,8),m.nstr(z[0]*z[1]-x*j,12))
print('e raw /e^7, extended area /e^8, extended pY /e^8, I drift/e^6')
for e in map(m.mpf,['.02','.01','.005','.0025','.00125']):
 z=(e,2*e);u=four(F,z);v=four(G,z);w=four(lambda z:G(C0(z)),z);s=four(lambda z:G(C(z)),z)
 print(m.nstr(e),*[m.nstr(vv,12) for vv in [norm(tuple(a-b for a,b in zip(u,v)))/e**7,norm(tuple(a-b for a,b in zip(u,w)))/e**8,norm(tuple(a-b for a,b in zip(u,s)))/e**8,(u[0]*u[1]-z[0]*z[1])/e**6]])
print('mpmath',m.__version__)
