"""Exact one-step pair lift and return projection, MAG-033.
Run next to MAG-031-coupled-return-response.py.
Uses its exact low canonical CHM jet. No full high-order physical Q jets.
"""
from pathlib import Path
src=Path(__file__).with_name('MAG-031-coupled-return-response.py').read_text()
exec(src.split('def run(n):')[0])
J=(y,-x)
sw=lambda p:R.from_dict({(j,i):a for (i,j),a in p.items()})
rev=lambda p:R.from_dict({(i,j):(-1)**j*a for (i,j),a in p.items()})
def vec(P):return P.diff(y),-P.diff(x)
def ch(P,N):
    v=vec(P)
    return tuple(tr(sum(z.diff(a)*b for a,b in zip((x,y),v))-comp(w,*F,N),N) for z,w in zip(F,v))
def hJ(v,d):return Hvec(-v[1],v[0],d)
for n in (8,12,16,24,32):
 N=n+3
 df=x**n-QQ(2*n,3*(n+1))*x**(n+1)
 dY=-mul(y,mul(df.diff(x),tr(h*h,3),N),N)
 dU=mul(uni(h,U,N),uni(df,S,N)-df-uni(df,U,N)+mul(uni(fp,S,N),dY,N),N)
 dV=dU-dY
 dF=(dU,mul(uni(df.diff(x),U,N),V,N)+mul(mul(uni(fp.diff(x),U,N),dU,N),V,N)+mul(uni(fp,U,N),dV,N))
 B=sum(QQ(-4,3)*QQ((i-2)*(n-i)*comb(n+2,i),(n+2)*(n+1))*x**i*y**(n+2-i) for i in range(4,n-1,2))
 W=sum(a/(QQ(-2,9)*(j-i))*x**(i-1)*y**(j-1) for (i,j),a in B.items())
 assert pb(H4,W)==B and rev(W)==-W and sw(W)==-W
 K=-((x+y)**(n+1)-x**(n+1)-y**(n+1))/(n+1)+x**n*y+x*y**n
 assert hJ(dF,n+1)==K
 P=(K+comp(K,*J,n+1))/2
 assert rev(P)==-P and all(min(ij)>=2 for ij in P)
 assert P-comp(P,*J,n+1)==K
 r=tuple(a-b for a,b in zip(dF,ch(W+P,N)))
 assert all(not tr(a,n) for a in r)
 K2=hJ(r,n+2)
 assert rev(K2)==-K2 and sw(K2)==K2 and all(min(ij)>=2 for ij in K2)
 Q=K2/2
 r=tuple(a-b for a,b in zip(dF,ch(W+P+Q,N)))
 assert all(not tr(a,n+1) for a in r)
 K3=hJ(r,n+3)
 P3=(K3+comp(K3,*J,n+3))/2
 assert rev(P3)==-P3 and all(min(ij)>=2 for ij in P3)
 r=tuple(a-b for a,b in zip(dF,ch(W+P+Q+P3,N)))
 assert all(not tr(a,n+2) for a in r),(n,r)
 H=pb(H4,Q)
 assert sw(H)==-H and all(i%2==j%2==0 for i,j in H)
 print(n,'PASS full pair to vector degree',n+2,'terms',len(W),len(P),len(Q),len(P3),'Qcentral',Q.get((n//2+1,n//2+1),0),flush=True)
 # Direct return of the matched pair's residual through n+3.
 rr=tuple(-hom(a,n+3) for a in r)
 rot=(x,y);dr=(R.zero,R.zero)
 for _ in range(4):
  dr=(dr[1]+comp(rr[0],*rot,N),-dr[0]+comp(rr[1],*rot,N));rot=(rot[1],-rot[0])
 actual=Hvec(*dr,n+4)
 assert sw(actual)==actual and all(i%2==j%2==0 and min(i,j)>=4 for i,j in actual)
 # Independently differentiate the entire target return and logarithm.
 T0=(x,y);dT=(R.zero,R.zero)
 for _ in range(4):
  dT=tuple(comp(p,*T0,N)+sum(mul(comp(z.diff(v),*T0,N),w,N) for v,w in zip((x,y),dT)) for p,z in zip(dF,F))
  T0=tuple(comp(p,*T0,5) for p in F)
 dL=tuple(tr(p-(comp(p,*T0,N)-p+sum(mul(comp(z.diff(v),*T0,N),w,N) for v,w in zip((x,y),dT))-p)/2,N) for p,z in zip(dT,T0))
 assert pb(H4,P)==Hvec(*dL,n+3)
 Z=pb(H6,W)-Hvec(*dL,n+4)
 proj=R.from_dict({(i,j):v for (i,j),v in Z.items() if i%2==j%2==0});proj=(proj+sw(proj))/2
 assert actual==Z+pb(H4,Q)==proj,(n,actual-Z-pb(H4,Q),actual-proj)
 print(n,'PAIR RETURN PROJECTION PASS',flush=True)
