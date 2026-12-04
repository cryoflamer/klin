import mpmath as m
m.mp.dps=75
rho=m.sqrt(3)/2;b=1/(2*rho);c=m.sqrt(1-b*b);k=b/c;h=1/m.sqrt(2)
f=lambda x:3*x/4+m.atanh(m.sin(x))/2-m.atanh(m.sqrt(3)*m.tan(x/2))/(2*m.sqrt(3))
def fp(x):
 C=m.cos(x);return (3*C*C-1)/(2*C*(2*C-1))
def fi(v):
 x=v
 for _ in range(6):x-=(f(x)-v)/fp(x)
 return x
g=lambda y:m.sin(y)+k*(1-m.cos(y));gp=lambda y:m.cos(y)+k*m.sin(y)
gi=lambda v:m.asin((v-k)/m.sqrt(1+k*k))+m.atan(k)
def F(z):
 p,Y=z;x=fi(p/gp(Y));t=b-c*fp(x)*g(Y)
 u=(1-rho*t-1j*rho*m.sqrt(1-t*t))*m.exp(1j*x);w=1-u
 tn=(1+rho*rho-abs(w)**2)/(2*rho);phi=m.arg(w)-m.atan2(rho*m.sqrt(1-tn*tn),1-rho*tn)
 Y=gi((b-tn)/(c*fp(phi)));return f(phi)*gp(Y),Y
def G(z):
 p,y=z;q=fi(p)+y;P=f(q)-p;return P,fi(P)-q
def four(M,z):
 for _ in range(4):z=M(z)
 return z
for i,j in [(1,1),(1,2),(2,-1)]:
 for e in map(m.mpf,['1e-3','1e-5','1e-7']):
  z=(i*e,j*e);u,v=four(F,z);x,y=four(G,z);pred=(-m.mpf(7)/4*i**4*j**3,m.mpf(7)/4*i**3*j**4)
  got=((u-x)/e**7,(v-y)/e**7);print(i,j,m.nstr(e),*[m.nstr(q,12) for q in got], 'err',m.nstr(max(abs(q-w) for q,w in zip(got,pred)),8))
print(m.__version__)
