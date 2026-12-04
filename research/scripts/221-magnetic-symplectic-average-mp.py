import mpmath as m
m.mp.dps=55
rho=m.sqrt(3)/2;b=1/(2*rho);c=m.sqrt(1-b*b);k=b/c
f=lambda x:3*x/4+m.atanh(m.sin(x))/2-m.atanh(m.sqrt(3)*m.tan(x/2))/(2*m.sqrt(3))
def fp(x):
 C=m.cos(x);return (3*C*C-1)/(2*C*(2*C-1))
def fi(v):
 x=v
 for _ in range(5):x-=(f(x)-v)/fp(x)
 return x
g=lambda y:m.sin(y)+k*(1-m.cos(y))
gp=lambda y:m.cos(y)+k*m.sin(y)
gi=lambda v:m.asin((v-k)/m.sqrt(1+k*k))+m.atan(k)
def flat(t,x):
 Y=gi((b-t)/(c*fp(x)));return f(x)*gp(Y),Y
def F(z):
 p,Y=z;x=fi(p/gp(Y));t=b-c*fp(x)*g(Y)
 u=(1-rho*t-1j*rho*m.sqrt(1-t*t))*m.exp(1j*x);w=1-u
 tn=(1+rho*rho-abs(w)**2)/(2*rho);phi=m.arg(w)-m.atan2(rho*m.sqrt(1-tn*tn),1-rho*tn)
 return flat(tn,phi)
def G(z):
 p,y=z;q=fi(p)+y;P=f(q)-p;return P,fi(P)-q
def Gi(z):
 p,y=z;q=fi(p)-y;P=f(q)-p;return P,q-fi(P)
def C(j,z):
 for _ in range(j):z=F(z)
 for _ in range(j):z=Gi(z)
 return z
def mixed(p,Y):
 X=y=0
 for j in range(4):
  q=Y
  for _ in range(5):q+=Y-C(j,(p,q))[1]
  X+=C(j,(p,q))[0]/4;y+=q/4
 return X,y
def K(z):
 p,y=z;Y=y
 for _ in range(5):Y+=y-mixed(p,Y)[1]
 return mixed(p,Y)[0],Y
def norm(v,w):return m.sqrt(sum((a-b)**2 for a,b in zip(v,w)))
for e in map(m.mpf,['.02','.01','.005','.0025','.00125']):
 z=(e,2*e);r=norm(K(F(z)),G(K(z)))
 print(m.nstr(e),m.nstr(r,12),m.nstr(r/e**7,12),flush=True)
print(m.__version__)
