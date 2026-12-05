import mpmath as m
m.mp.dps=70
N=5

def add(*ps):
 d={}
 for p in ps:
  for a,v in p.items():d[a]=d.get(a,0)+v
 return d

def scale(p,c):return {a:v*c for a,v in p.items()}
def mul(p,q):
 d={}
 for (i,j),v in p.items():
  for (k,l),w in q.items():
   if i+k<=N:d[i+k,j+l]=d.get((i+k,j+l),0)+v*w
 return d

def fun(p,u):
 p2=mul(p,p);p3=mul(p2,p);return add(p,scale(p2,(1-u)/2),scale(p3,-u/6),scale(mul(p3,p2),u/120))
def shift(p,t):return {(i,j):v*m.exp(1j*j*t) for (i,j),v in p.items()}
def resid(p,t,k,u):return add(fun(scale(add(p,shift(p,t)),m.mpf('.5')),u),fun(scale(add(p,shift(p,-t)),m.mpf('.5')),u),scale(fun(p,u),-k))
def lind(k,u):
 t=m.acos(k-1);s=m.sin(t);p={(1,1):m.mpf('.5'),(1,-1):m.mpf('.5')}
 for n in range(2,6):
  r=resid(p,t,k,u);print('n',n,'fund',m.nstr(2*r.get((n,1),0),25))
  if n==3:assert abs(r[n,1])<m.mpf('1e-60')
  if n==5:return 2*r[n,1]/s*16/s**2
  for j in range(-n,n+1):
   if abs(j)!=1:p[n,j]=-r.get((n,j),0)/(m.cos(j*t)-(k-1))

# independent complex parameterization conjugacy F(H)=H(N)
def pmul(p,q):
 d={}
 for (i,j),v in p.items():
  for (k,l),w in q.items():
   if i+j+k+l<=5:d[i+k,j+l]=d.get((i+k,j+l),0)+v*w
 return d

def polyfun(p,u):
 p2=pmul(p,p);p3=pmul(p,p2);return add(p,scale(p2,(1-u)/2),scale(p3,-u/6),scale(pmul(p3,p2),u/120))
def inv(p,u):
 q=p.copy()
 for n in range(2,6):
  d=add(p,scale(polyfun(q,u),-1));q=add(q,{a:v for a,v in d.items() if sum(a)==n})
 return q

def conj(p):return {(j,i):m.conj(v) for (i,j),v in p.items()}
def normal(k,u):
 t=m.acos(k-1);s=m.sin(t);l=m.sqrt(2/s);lam=m.exp(1j*t);H={(1,0):1}
 for n in range(2,6):
  x=scale(add(H,conj(H)),m.mpf('.5'));y=scale(add(H,scale(conj(H),-1)),1/(2j));q=scale(x,l);p=add(scale(y,1/l),scale(q,k/2));pp=add(scale(polyfun(q,u),k),scale(p,-1));qq=add(scale(inv(pp,u),2),scale(q,-1));Z=add(scale(qq,1/l),scale(add(pp,scale(qq,-k/2)),1j*l))
  R={a:v for a,v in Z.items() if sum(a)==n}
  for (i,j),v in R.items():
   if i-j==1:
    if n==3:assert abs(v)<m.mpf('1e-60'),v
    if n==5:return 4*v/(1j*lam)
   else:H[i,j]=v/(lam**(i-j)-lam)
for cls in [1,2]:
 M=(cls+m.sqrt(cls*cls+4))/2;k=1+m.cos(2*m.pi/M);C=2*k/(1-2*k);u=2*C/(2*C+1+m.sqrt(4*C+1));print('class',cls,'k',m.nstr(k,40),'u',m.nstr(u,40))
 b=lind(k,u);b2=normal(k,u);print('gamma',m.nstr(b,45),m.nstr(b2,45),'difference',m.nstr(abs(b-b2),10));assert abs(b-b2)<m.mpf('1e-55')
