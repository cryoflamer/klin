import mpmath as m
m.mp.dps=55
rho=m.sqrt(3)/2;b=1/(2*rho);c=m.sqrt(1-b*b);k=b/c
f=lambda x:3*x/4+m.atanh(m.sin(x))/2-m.atanh(m.sqrt(3)*m.tan(x/2))/(2*m.sqrt(3))
def fp(x):
 C=m.cos(x);return (3*C*C-1)/(2*C*(2*C-1))
def fi(v):
 x=v
 for _ in range(6):x-=(f(x)-v)/fp(x)
 return x
g=lambda y:m.sin(y)+k*(1-m.cos(y));gp=lambda y:m.cos(y)+k*m.sin(y)
gi=lambda v:m.asin((v-k)/m.sqrt(1+k*k))+m.atan(k)
def flat(x,y):
 Y=gi(y/fp(x));return f(x)*gp(Y),Y
def unflat(z):
 p,Y=z;x=fi(p/gp(Y));return x,fp(x)*g(Y)
def F(z):
 x,y=z;t=b-c*y;a=1-rho*t;d=rho*m.sqrt(1-t*t)
 X=1-a*m.cos(x)-d*m.sin(x);Y=d*m.cos(x)-a*m.sin(x)
 tn=(1+rho*rho-X*X-Y*Y)/(2*rho);A=1-rho*tn;B=rho*m.sqrt(1-tn*tn)
 return m.atan((Y*A-X*B)/(X*A+Y*B)),(b-tn)/c
def Gi(z):
 p,y=z;q=fi(p)-y;P=f(q)-p;return P,q-fi(P)
def D(z):
 for _ in range(4):z=F(z)
 z=flat(*z)
 for _ in range(4):z=Gi(z)
 return unflat(z)
def mixed(x,v):
 # fixed input x and output product J=x*v; solve for input y.
 y=v
 for _ in range(7):
  X,Y=D((x,y));y+=v-X*Y/x
 X,Y=D((x,y));return y,m.log(X/x),abs(X*Y-x*v)
def diag(J,n):
 a=m.sqrt(abs(J));v=J/a
 return sum(mixed(a*m.exp(2j*m.pi*l/n),v*m.exp(-2j*m.pi*l/n))[1] for l in range(n))/n
print('mpmath',m.__version__)
for J in map(m.mpf,['.004','.001','.00025','-.001']):
 d16=diag(J,16);d32=diag(J,32)
 print('diag',m.nstr(J),m.nstr(d32,16),'ratio',m.nstr(d32/J**3,12),'quadrature delta',m.nstr(abs(d16-d32),6),flush=True)
for e in map(m.mpf,['.02','.01','.005']):
 x=e;v=2*e;J=x*v;y,A,err=mixed(x,v);d=diag(J,24);X,Y=D((x,y));Xr=X*m.exp(-d);Yr=Y*m.exp(d)
 print('mixed',m.nstr(e),'dI',m.nstr(x*y-J,14),'dI/e9',m.nstr((x*y-J)/e**9,12),'shift residual',m.nstr(A-d,12),'ratio',m.nstr((A-d)/e**7,12),'reconstruction',m.nstr(max(abs(Xr*m.exp(d)-X),abs(Yr*m.exp(-d)-Y),err),6),flush=True)
