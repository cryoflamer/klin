import mpmath as mp
import sys,json
mp.mp.dps=36
f=lambda t:t+t*t/2
F=lambda t:t*t/2+t*t*t/6
def shoot(x,k,n,full=False):
 p=x;y=mp.mpf(0);a=mp.mpf(1);b=e=h=mp.mpf(0);A=D=mp.mpf(1);B=C=mp.mpf(0);ts=[];ps=[];pts=[]
 for j in range(n if full else n//2):
  r=mp.sqrt(1+2*p);t=r-1+y;g=f(t);u=k*g-p;s=mp.sqrt(1+2*u);v=k*(1+t);aa=v/r-1;bb=v;cc=aa/s-1/r;dd=v/s-1
  if full:
   A,B,C,D=aa*A+bb*C,aa*B+bb*D,cc*A+dd*C,cc*B+dd*D;ts.append(t);ps.append(p);pts.append((p,y))
  else:a,b=aa*a+bb*b,cc*a+dd*b;e,h=aa*e+bb*h+g,cc*e+dd*h+g/s
  p,y=u,s-1-t
 if full:
  S=mp.fsum(2*F((t+t1)/2)-k*F(t) for t,t1 in zip(ts,ts[1:]+ts[:1]));dS=-mp.fsum(F(t) for t in ts);err=mp.sqrt((p-x)**2+y*y);sep=min(mp.sqrt((p-x)**2+y*y) for p,y in pts[1:]);return S,dS,(2-A-D)/4,err,sep,min(ps)
 r=mp.sqrt(1+2*p);t=r-1+y;v=k*(1+t)/2;return p-k*f(t)/2,(1-v/r)*a-v*b,(1-v/r)*e-v*h-f(t)/2

def solve(x,k,n):
 for j in range(16):
  g,d,dk=shoot(x,k,n)
  if abs(g)<mp.mpf('1e-29'):break
  dx=g/d
  if abs(dx)>mp.mpf('.0001'):raise ValueError('step '+str(dx))
  x-=dx
 else:raise ValueError('iterations')
 return x,-dk/d

def run(q,ks,a,b):
 xs=list(map(mp.mpf,[a,b]));sl=[mp.mpf(0)]*2;kold=mp.mpf(ks[0])
 for K in ks:
  k=mp.mpf(K)
  try:r=[solve(x+(k-kold)*s,k,7*q) for x,s in zip(xs,sl)]
  except Exception as ex:print('FAIL',q,K,ex,flush=True);break
  xs,sl=map(list,zip(*r));kold=k
  a,b=[shoot(x,k,7*q,True) for x in xs];gap=a[0]-b[0];dg=mp.sign(gap)*(a[1]-b[1]);print(json.dumps(dict(q=q,k=K,x=[mp.nstr(x,30) for x in xs],gap=mp.nstr(abs(gap),18),dg=mp.nstr(dg,18),R=[mp.nstr(v[2],16) for v in [a,b]],err=mp.nstr(max(a[3],b[3]),5),sep=mp.nstr(min(a[4],b[4]),7),minP=mp.nstr(min(a[5],b[5]),9))),flush=True)
if __name__=='__main__':run(int(sys.argv[1]),sys.argv[4:],sys.argv[2],sys.argv[3])
