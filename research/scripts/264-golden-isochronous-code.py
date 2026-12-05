import mpmath as m
import sys
N=int(sys.argv[1]) if len(sys.argv)>1 else 17
m.mp.dps=int(sys.argv[2]) if len(sys.argv)>2 else 80
M=(1+m.sqrt(5))/2
k=1+m.cos(2*m.pi/M); c=k-1; theta=m.acos(c); t=m.cos(theta/2)
C={j:m.cos(j*theta/2) for j in range(-N,N+1)}
L={j:m.cos(j*theta)-c for j in range(-N,N+1)}
P={(1,1):m.mpf('.5'),(1,-1):m.mpf('.5')}; a={1:m.mpf(1),2:m.mpf('.5')}
def mul(A,B,n):
 D={}
 for (i,j),v in A.items():
  for (l,h),w in B.items():
   if i+l<=n: D[i+l,j+h]=D.get((i+l,j+h),0)+v*w
 return D
def residual(n):
 W={ij:v*C[ij[1]] for ij,v in P.items()}; V=P; Z=W; R={}
 for r in range(2,n+1):
  V=mul(V,P,n); Z=mul(Z,W,n)
  if not a.get(r,0):continue
  for j in range(-n,n+1,2):
   R[j]=R.get(j,0)+a[r]*(2*C[j]*Z.get((n,j),0)-k*V.get((n,j),0))
 return R
for n in range(2,N+1):
 R=residual(n)
 if n%2 and n>=3:
  # first harmonic coefficient of cos^n(phi)
  D=m.binomial(n,(n-1)//2)/2**n*(2*t**(n+1)-k)
  a[n]=-R[1]/D
  for j in range(-n,n+1,2):
   R[j]=R.get(j,0)+a[n]*m.binomial(n,(n-j)//2)/2**n*(2*C[j]*t**n-k)
  assert abs(R[1])<m.mpf('1e-50')
 else:a[n]=a.get(n,m.mpf(0))
 for j in range(0,n+1):
  if j%2!=n%2 or j==1:continue
  v=-R.get(j,0)/L[j]
  P[n,j]=P[n,-j]=v
 print(n,m.nstr(a[n],30), 'root',m.nstr(abs(a[n])**(m.mpf(1)/n),8),'shape',m.nstr(max(abs(v) for (i,j),v in P.items() if i==n),8),flush=True)
print('k',m.nstr(k,40),'theta',m.nstr(theta,40))
def qeval(A,phi):return sum(v*A**i*m.cos(j*phi) for (i,j),v in P.items())
def f(x):return sum(v*x**i for i,v in a.items())
prev=None
for A in map(m.mpf,['.04','.02','.01','.005']):
 err=m.mpf(0)
 for j in range(16):
  phi=2*m.pi*j/16
  q=qeval(A,phi); qprev=qeval(A,phi-theta); qnext=qeval(A,phi+theta)
  p=f((qprev+q)/2); pn=k*f(q)-p
  root=m.findroot(lambda x:f(x)-pn,(pn,pn+m.mpf('.0001')),tol=m.mpf(10)**(-m.mp.dps+10))
  qn=2*root-q; targetp=f((q+qnext)/2)
  err=max(err,abs(qn-qnext),abs(pn-targetp))
 print('direct',m.nstr(A,5),m.nstr(err,15),'order',m.nstr(m.log(prev/err,2),10) if prev else '-',flush=True)
 prev=err
