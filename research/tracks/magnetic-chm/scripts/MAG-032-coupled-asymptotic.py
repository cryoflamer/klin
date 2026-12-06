"""MAG-032: fixed-offset rational stencil for canonical return-only response.
Uses the low jets and direct verification routine from MAG-031.
Run with --check to repeat 12 exact coefficient comparisons.
"""
from pathlib import Path
source=Path(__file__).with_name('MAG-031-coupled-return-response.py').read_text()
exec(source.split('def run(n):')[0])
from functools import lru_cache
n=s.symbols('n', positive=True, integer=True)
c=n/2+2
N=5
Tseq=[(x,y)]
for _ in range(4):Tseq.append(tuple(comp(p,*Tseq[-1],N) for p in F))
# Terms are (weight, low-jet base, exponent offset from n).
dY=[(-n*y.as_expr()*tr(h*h,3).as_expr(),x,-1),(2*n*y.as_expr()*tr(h*h,3).as_expr()/3,x,0)]
def times(terms,p):return [(s.expand(w*p.as_expr()),z,e) for w,z,e in terms]
def add(*ts):return sum((list(t) for t in ts),[])
def df(z):return [(s.S.One,z,0),(-2*n/(3*(n+1)),z,1)]
def dfp(z):return [(n,z,-1),(-2*n/3,z,0)]
def neg(ts):return [(-w,z,e) for w,z,e in ts]
dU=times(add(df(S),neg(df(x)),neg(df(U)),times(dY,uni(fp,S,N))),uni(h,U,N))
dV=add(dU,neg(dY))
dF=[dU,add(times(dfp(U),V),times(dU,mul(uni(fp.diff(x),U,N),V,N)),times(dV,uni(fp,U,N)))]
terms=[[],[]]
for k in range(4):
 for a in range(2):
  for b,v in enumerate((x,y)):
   down=comp(Tseq[3-k][a].diff(v),*Tseq[k+1],N)
   if not down:continue
   for w,z,e in dF[b]:
    wp=s.Poly(w,x.as_expr(),y.as_expr());ww={}
    for (i,j),coef in wp.terms():
     if i+j>4-e:continue
     for ij,vv in mul(power(Tseq[k][0],i,N),power(Tseq[k][1],j,N),N).items():ww[ij]=ww.get(ij,0)+coef*s.Rational(vv)
    ww2={}
    for (i,j),coef in ww.items():
     for (l,m),v0 in down.items():
      if i+j+l+m<=3-e:ww2[i+l,j+m]=ww2.get((i+l,j+m),0)+coef*s.Rational(v0)
    base=comp(z,*Tseq[k],N)
    lin=hom(base,1);tail=base-lin
    for a0 in range(5):
     tt=power(tail,a0,min(8,3-e+a0)) if a0 else R.one
     fac=s.prod(n+e-i for i in range(a0))/s.factorial(a0)
     for (i,j),coef in ww2.items():
      for (l,m),v0 in tt.items():
       deg=i+j+l+m+e-a0
       if deg in (1,3):terms[a].append((deg,i+l,j+m,e-a0,lin,coef*s.Rational(v0)*fac))
@lru_cache(None)
def br(e,b):
 def ratio(x,k):return s.prod(x+i for i in range(1,k+1)) if k>=0 else 1/s.prod(x-i for i in range(-k))
 return s.cancel(ratio(n+4,e-4)/(ratio(c,b-2)*ratio(c,e-b-2)))
@lru_cache(None)
def extract(a,deg,b):
 out=0
 for dd,i,j,e,lin,coef in terms[a]:
  if dd!=deg:continue
  a0=lin.get((1,0),0);b0=lin.get((0,1),0)
  if not a0 or not b0:continue # axes do not contribute to fixed central offsets at sufficiently large n
  assert abs(a0)==abs(b0)==1
  sign=int(a0)**((b-i)%2)*int(b0)**((e-b+i)%2)
  out+=sign*coef*br(e,b-i)
 return s.cancel(out)
@lru_cache(None)
def bnorm(b):
 i=n/2+b
 return -s.Rational(4,3)*(i-2)*(n-i)*br(2,b)/((n+2)*(n+1)) if b%2==0 else s.S.Zero
@lru_cache(None)
def dlead(a,b):
 return (n+2-(n/2+b))*bnorm(b) if a==0 else -(n/2+b+1)*bnorm(b+1)
def corr(b):
 out=0
 T3=[H4.diff(y),-H4.diff(x)]
 for j,z in enumerate((x,y)):
  for (i,l),coef in T3[j].items():
   bb=b-i+(j==0);expo=(n/2+bb) if j==0 else (n+1-(n/2+bb))
   out+=s.Rational(coef)*expo*dlead(0,bb)
  for (i,l),coef in T3[0].diff(z).items():out+=s.Rational(coef)*dlead(j,b-i)
 return s.cancel(out/2)
@lru_cache(None)
def B4(b):return s.cancel((extract(0,3,b)-corr(b))/(n/2+4-b))
@lru_cache(None)
def W(b):
 return s.cancel(bnorm(b+1)/(s.Rational(-2,9)*(-2*b))) if b%2 else s.S.Zero
@lru_cache(None)
def Z(b):
 out=0
 for (i,j),coef in H6.items():
  bb=b-i+1;p=n/2+bb;q=n-p
  out+=s.Rational(coef)*(i*q-j*p)*W(bb)
 return s.cancel(out-B4(b))
@lru_cache(None)
def Zs(b):return s.cancel((Z(b)+Z(4-b))/2)
def V(j):
 b=2-2*j;i=n/2+b
 beta=(i-2)*(n+2-i)/(c-2)**2*br(4,b)
 return s.cancel((Zs(b)-beta*Zs(2))/(s.Rational(-2,9)*4*j))
if __name__=='__main__':
 print('terms',list(map(len,terms)),flush=True)
 for j in range(1,5):
  v=V(j);lim=s.limit(v/n,n,s.oo)
  assert lim==-s.Rational(j,64*(4*j*j-1))
  print('j',j,'V/N',s.factor(v),'limit/n',lim,flush=True)
  print('values',[(nn,s.factor(v.subs(n,nn)*s.binomial(nn+4,(nn+4)//2))) for nn in (16,24,32)],flush=True)
 a1,a2=-s.Rational(1,32),-s.Rational(1,96)
 v1,v2=-s.Rational(1,192),-s.Rational(1,480)
 lower=abs(a1*v2-a2*v1)/(abs(v1)+abs(v2))
 assert lower==s.Rational(1,672)
 print('liminf M/n lower',lower)
 if '--check' in sys.argv:
  ns={}
  exec(source.split('for n in map(int,sys.argv')[0],ns)
  for nn in (12,16,24,32):
   aa,vv=ns['run'](nn)
   for j in range(1,min(4,len(vv))+1):
    if nn<24 and j>2:continue
    assert V(j).subs(n,nn)*comb(nn+4,(nn+4)//2)==s.Rational(vv[j-1])
   print('stencil vs full PASS',nn,flush=True)
