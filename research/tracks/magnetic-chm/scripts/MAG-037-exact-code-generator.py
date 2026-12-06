"""MAG-037: exact pulled-back code-variation generator and free-column response.
Requires MAG-031-coupled-return-response.py in the same directory.
Run with --symbolic for the rational stencil, otherwise four finite checks.
"""
from pathlib import Path
exec(Path(__file__).with_name('MAG-031-coupled-return-response.py').read_text().split('def run(n):')[0])
from functools import lru_cache
Ts=[(x,y)]
for k in range(4):Ts.append(tuple(comp(z,*Ts[-1],5) for z in F))
Ss=[comp(S,*Ts[k],5) for k in range(4)]
assert [tr(z,2) for z in Ss]==[x+y+x*y/3,y-x-x*y/3,-x-y+x*y/3,x-y-x*y/3]
def diagonal(p,k):
 return sum(c*QQ.convert(s.binomial(-s.Rational(k+1,2),(2*k-i-j)//2))*comb((2*k-i-j)//2,(k-i)//2)/12**((2*k-i-j)//2) for (i,j),c in p.items() if i<=k and j<=k and (k-i)%2==0 and (k-j)%2==0)
def run(n,check=False):
 N=n+4
 df=x**n-QQ(2*n,3*(n+1))*x**(n+1)
 G=R.from_dict({(i+1,0):v/(i+1) for (i,j),v in df.items()})
 L=G-mul(y,mul(h,df,N),N)
 P=uni(G,x,N)+uni(G,U,N)-uni(G,S,N)+mul(S-x,df,N)+mul(S-U,uni(df,U,N),N)
 assert P==tr(2*G-uni(G,S,N)+comp(L,*F,N)-L,N)
 Rgen=tr(sum(2*uni(G,z[0],N)-uni(G,Ss[k],N) for k,z in enumerate(Ts[:4]))+comp(L,*Ts[4],N)-L,N)
 assert Rgen==sum(comp(P,*z,N) for z in Ts[:4])
 assert not tr(Rgen,n+1)
 B=sum(QQ(-4,3)*QQ((i-2)*(n-i)*comb(n+2,i),(n+2)*(n+1))*x**i*y**(n+2-i) for i in range(4,n-1,2))
 assert hom(Rgen,n+2)==B
 if check:
  N1=N-1
  dY=-mul(y,mul(df.diff(x),tr(h*h,3),N1),N1)
  dU=mul(uni(h,U,N1),uni(df,S,N1)-df-uni(df,U,N1)+mul(uni(fp,S,N1),dY,N1),N1)
  dV=dU-dY
  dF=(dU,mul(uni(df.diff(x),U,N1),V,N1)+mul(mul(uni(fp.diff(x),U,N1),dU,N1),V,N1)+mul(uni(fp,U,N1),dV,N1))
  XP=P.diff(y),-P.diff(x)
  assert tuple(tr(z.diff(x)*XP[0]+z.diff(y)*XP[1],N1) for z in F)==dF
  dT=(R.zero,R.zero)
  for j in range(4):
   dT=tuple(comp(p,*Ts[j],N1)+sum(mul(comp(z.diff(v),*Ts[j],N1),w,N1) for v,w in zip((x,y),dT)) for p,z in zip(dF,F))
  XP=Rgen.diff(y),-Rgen.diff(x)
  assert tuple(tr(z.diff(x)*XP[0]+z.diff(y)*XP[1],N1) for z in Ts[4])==dT
  print('direct variation PASS',n,flush=True)
 k=(n+2)//2
 assert diagonal(Rgen,k)==0
 ratio=diagonal(Rgen,k+1)/B.get((k-1,k+1))
 assert ratio==QQ(n**4-33*n**3-136*n*n+156*n-144,216*n*(n-4))
 print(n,'projected/neighbor',ratio,'ratio/n²',float(ratio/n**2),flush=True)
def symbolic():
 n=s.symbols('n',integer=True,positive=True); C=n/2+2
 @lru_cache(None)
 def br(e,b):
  def fac(a,k):return s.prod(a+j for j in range(1,k+1)) if k>=0 else 1/s.prod(a-j for j in range(-k))
  return fac(n+4,e-4)/(fac(C,b)*fac(C,e-4-b))
 value=0
 for z in Ss:
  lin=hom(z,1);tail=z-lin
  for e,weight in ((1,1/(n+1)),(2,-2*n/(3*(n+1)*(n+2)))):
   for a in range(1,4):
    fac=s.prod(n+e-i for i in range(a))/s.factorial(a)
    tt=hom(power(tail,a,7),4-e+a)
    for (i,j),c in tt.items():
     sign=int(lin.get((1,0)))**(i%2)*int(lin.get((0,1)))**((e-a+i)%2)
     value-=weight*fac*s.Rational(c)*sign*br(e-a,-i)
 value=s.factor(value)
 assert s.cancel(value+(n+4)*(n**3-28*n*n-6*n-36)/(2592*(n+1)*(n+3)))==0
 near=-s.Rational(4,3)*(C-2)*(n-C)*br(2,0)/((n+2)*(n+1))
 res=s.factor(value-(C+1)/12*near)
 ratio=s.factor(res/near)
 assert s.cancel(ratio-(n**4-33*n**3-136*n*n+156*n-144)/(216*n*(n-4)))==0
 assert s.limit(ratio/n**2,n,s.oo)==s.Rational(1,216)
 print('raw central/N',value,'projected/neighbor',ratio,flush=True)
 for nn in (8,12,16,20,32,64,128,256):print(nn,ratio.subs(n,nn),float((ratio/n**2).subs(n,nn)))
if '--symbolic' in sys.argv:symbolic()
else:
 for n in (8,12,16,20):run(n,n<=12)
