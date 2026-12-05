"""Univariate fixed-point graph recursion; integer arithmetic rounded after each operation."""
import sys,time,json,math
from pathlib import Path
N=int(sys.argv[1]) if len(sys.argv)>1 else 128
P=int(sys.argv[2]) if len(sys.argv)>2 else 512
S=1<<P
class C:
 __slots__=('r','i')
 def __init__(self,r=0,i=0):self.r=r;self.i=i
 def __add__(a,b):return C(a.r+b.r,a.i+b.i)
 def __sub__(a,b):return C(a.r-b.r,a.i-b.i)
 def __neg__(a):return C(-a.r,-a.i)
 def __mul__(a,b):return C((a.r*b.r-a.i*b.i)>>P,(a.r*b.i+a.i*b.r)>>P)
 def __truediv__(a,b):
  d=b.r*b.r+b.i*b.i
  return C(((a.r*b.r+a.i*b.i)<<P)//d,((a.i*b.r-a.r*b.i)<<P)//d)
Z=C();ONE=C(S);I=C(0,S)
def q(a,b=1):return C((a*S)//b)
def const(n,c=Z):return [c]+[Z]*n
def conv(a,b,n):
 ma=max(map(abs,a));mb=max(map(abs,b))
 if not ma or not mb:return [0]*n
 w=(ma.bit_length()+mb.bit_length()+len(a).bit_length()+3+7)//8;bits=8*w;off=1<<(bits-1)
 def pack(a):
  x=int.from_bytes(b''.join((v+off).to_bytes(w,'little') for v in a),'little')
  return x-off*((1<<(bits*len(a)))-1)//((1<<bits)-1)
 p=pack(a)*pack(b);p=(p+off*((1<<(bits*n))-1)//((1<<bits)-1))&((1<<(bits*n))-1)
 bs=p.to_bytes(w*n,'little')
 return [int.from_bytes(bs[j:j+w],'little')-off for j in range(0,w*n,w)]
def mul(a,b):
 n=len(a);ar=[v.r for v in a];ai=[v.i for v in a];br=[v.r for v in b];bi=[v.i for v in b]
 ac=conv(ar,br,n);bd=conv(ai,bi,n);ab=conv([r+i for r,i in zip(ar,ai)],[r+i for r,i in zip(br,bi)],n)
 return [C((x-y)>>P,(z-x-y)>>P) for x,y,z in zip(ac,bd,ab)]
def add(a,b):return [x+y for x,y in zip(a,b)]
def sub(a,b):return [x-y for x,y in zip(a,b)]
def div(a,b):return [C(x.r//b,x.i//b) for x in a]
def times(a,b):return [C(x.r*b,x.i*b) for x in a]
def dot(a,b):
 return C(sum(x.r*y.r-x.i*y.i for x,y in zip(a,b))>>P,sum(x.r*y.i+x.i*y.r for x,y in zip(a,b))>>P)
def inv(a):
 b=[ONE/a[0]]
 for j in range(1,len(a)):b.append(-dot(a[1:j+1],b[::-1])/a[0])
 return b
def sqrt(a):
 assert a[0].i==0
 b=[C(math.isqrt(a[0].r*S))];d=b[0]+b[0]
 for j in range(1,len(a)):b.append((a[j]-dot(b[1:j],b[j-1:0:-1]))/d)
 return b
# x_phys=t/8, y_phys=G(t)/8
def F(x,y):
 n=len(x)-1;a=sub(const(n,q(1,2)),div(x,8));b=sub(const(n,ONE),div(y,8))
 s=add(mul(a,a),div(mul(b,b),2));U=add(s,const(n,q(1,4)));si=inv(s)
 c=add(sub(div(s,2),const(n,q(3,4))),div(si,32));k=mul(mul(U,sqrt(sub(times(s,2),div(mul(U,U),2)))),si)
 X=times(sub(add(mul(c,a),div(mul(k,b),2)),const(n,q(1,2))),8);Y=times(add(sub(mul(c,b),mul(k,a)),const(n,ONE)),8)
 X[0]=Y[0]=Z
 return X,Y
def compose(g,x):
 out=const(len(x)-1)
 for c in g[::-1]:out=mul(out,x);out[0]=out[0]+c
 return out
def residual(g,n,one=False):
 x=const(n);x[1]=ONE;y=const(n);y[:min(len(g),n+1)]=g[:n+1];X,Y=x,y.copy()
 for _ in range(1 if one else 4):X,Y=F(X,Y)
 if not one:X[:5]=x[:5];Y[:5]=y[:5]
 return sub(Y,compose(y,X))
def save(g,k):
 out={'N':k,'P':P,'scale':'1/8','coefficients':[[str(z.r),str(z.i)] for z in g]}
 Path(f'graph-{N}-{P}.json').write_text(json.dumps(out)+'\n')
def run():
 g=const(N);g[1]=I;start=time.time()
 for k in range(2,N+1):
  if k==2:c=Z
  elif k%4==3:
   v=residual(g[:k],k+4)[k+4];c=-v/C(0,(k+5)*S//8192)
  else:
   ir=(0,-1,0,1)[k%4];rr=(1,0,-1,0)[k%4];v=residual(g[:k],k,True)[k];c=-v/C(-rr*S,(1-ir)*S)
  g[k]=C(c.r,0) if k%2==0 else C(0,c.i)
  if k%8==0:print(k,math.log10(max(abs(c.r),abs(c.i),1))-P*math.log10(2),'elapsed',round(time.time()-start,2),flush=True)
  if k%16==0 or k==N:save(g[:k+1],k)
 return g
if __name__=='__main__':
 g=run()
 for n,one in [(N,True),(N+4,False)]:
  res=residual(g,n,one)
  print('residual',n,one,math.log10(max(max(abs(z.r),abs(z.i)) for z in res))-P*math.log10(2),flush=True)
