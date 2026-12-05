import sys,json,time
from pathlib import Path
from sympy.polys.rings import ring
from sympy import QQ
from fractions import Fraction
from math import comb
N=int(sys.argv[1]) if len(sys.argv)>1 else 17
r,x,y=ring('x,y',QQ)
def tr(p,n=N):return r.from_dict({m:c for m,c in p.items() if sum(m)<=n})
def hom(p,n):return r.from_dict({m:c for m,c in p.items() if sum(m)==n})
def mul(a,b):return tr(a*b)
def pw(a,n):
 p=r.one
 for _ in range(n):p=mul(p,a)
 return p
def uni(cs,a):
 p=r.zero
 for c in reversed(cs):p=mul(p,a)+c
 return p
def inv(a):
 c=a.get((0,0));return uni([(-1)**i/c for i in range(N+1)],(a-c)/c)
def integ(a):return r.from_dict({(i+1,j):c/(i+1) for (i,j),c in a.items() if i+j<N})
def root(a):
 cs=[QQ.one]
 for i in range(1,N+1):cs.append(cs[-1]*(QQ(1,2)-i+1)/i)
 return uni(cs,a-1)
def mono(a):return [a.get((i,0),0) for i in range(N+1)]
def comp(p,a,b):
 aa=[r.one];bb=[r.one]
 for i in range(max((i for i,j in p),default=0)):aa.append(mul(aa[-1],a))
 for i in range(max((j for i,j in p),default=0)):bb.append(mul(bb[-1],b))
 return sum((c*mul(aa[i],bb[j]) for (i,j),c in p.items()),r.zero)
def qrat(s):
 f=Fraction(s);return QQ(f.numerator,f.denominator)
def qchart(boundary,records):
 z=root(1-x-x*x/2);C=(1+x+2*z)/3;U=(1+x-z)/3
 K=sum((c*2**j*pw(U,2*j) for j,c in enumerate(boundary,2)),r.zero)
 I=integ(mul(K,inv(C-U)));b=integ(inv(2*C-1-mul(C-U,I)))
 bv=r.from_dict({(i-1,j):c for (i,j),c in b.items() if i});ib=inv(bv);iz=inv(z)
 power=r.one;tc=[QQ.zero]
 for k in range(1,N+1):
  power=mul(power,ib);tc.append(mul(iz,power).get((k-1,0),0)/k)
 def vw(X,Y):
  S=tr(X*X+Y*Y/2-QQ(3,4));A=(1+S)/2;B=root(1+S-S*S/2)
  return -S,tr(QQ(4,3)*(B*X+A*Y))
 def val(v,w):
  vp=[r.one];wp=[r.one];w2=mul(w,w)
  for i in range(N):vp.append(mul(vp[-1],v))
  for i in range(N//2):wp.append(mul(wp[-1],w2))
  q=uni(mono(b),v)
  for j,c in enumerate(boundary,2):q+=c/2**(j+1)*mul(vp[2],wp[j])
  for n,_,cs,_ in records:
   for j,c in enumerate(cs,1):q+=qrat(c)*mul(vp[n-2*j],wp[j])
  return q
 X=x+QQ(1,2);Y=y-1
 v,w=vw(X,Y);q=val(v,w);rr=val(*vw(1-X,Y))
 S=-v;A=(1+S)/2;B=root(1+S-S*S/2);iv=inv(S+QQ(3,4))
 C=mul(tr(A*A-B*B/2),iv);D=mul(tr(A*B),iv)
 XB=tr(C*X-D*Y);YB=tr(-2*D*X-C*Y)
 print('chart',time.time()-start,flush=True)
 rb=val(*vw(1-XB,YB));u=uni(tc,q);t=uni(tc,q+rr);z=t-u
 delta=uni(tc,q+rb)+t-2*u
 return u,z,delta

def residual(boundary,records):
 u,z,delta=qchart(boundary,records)
 assert not tr(delta,N-2),tr(delta,N-2)
 print('delta computed',time.time()-start,flush=True)
 a=(y-x)/2;b=(y+x)/2
 du=comp(hom(u,2),a,b);dz=comp(hom(z,2),a,b)
 a+= (du-dz)/2;b-= (du+dz)/2
 assert tr(comp(tr(u,2),a,b),2)==x and tr(comp(tr(z,2),a,b),2)==y
 A=y-x*y/2;B=x+x*y/2
 d=comp(hom(delta,N-1)+hom(delta,N),tr(comp(a,A,B),2),tr(comp(b,A,B),2))
 d0=hom(d,N-1);d1=hom(d,N)
 e1=d1+tr(d0.diff(y)*x*y/2-y*d0/2)
 def rot(a,k):return comp(a,*[(x,y),(y,-x),(-x,-y),(-y,x)][k])
 R0=-rot(e1,0)+rot(e1,2);R1=-rot(e1,1)+rot(e1,3)
 H=r.from_dict({(i,j+1):c/(j+1) for (i,j),c in R0.items()})
 assert H.diff(x)==-R1,(H.diff(x)+R1)
 assert H and all(i>=4 and j>=4 and i%2==0 and j%2==0 and H.get((j,i),0)==c for (i,j),c in H.items()),H
 return H

def analyze(H):
 D=N+1;ids=list(range(4,D//2+1,2));lam=[QQ.one]
 for i in range(0,D,2):lam.append(lam[-1]*QQ(3*i+1-D,2*D-3*i-5))
 weights={i:lam[i//2]*(1 if i*2==D else 2) for i in ids}
 B={i:-QQ(2,D*(D-1))*(i-2)*(D-2-i)*comb(D,i) for i in ids}
 h={i:H.get((i,D-i),0) for i in ids}
 ell=lambda a:sum(weights[i]*a.get(i,0) for i in ids)
 eps=ell(h)/ell(B);g={i:h[i]-eps*B[i] for i in ids};P={}
 for i in ids[:-1]:P[i]=(g[i]-QQ(2*D-3*(i-2)-5,4)*P.get(i-2,0))/QQ(D-3*i-1,4)
 last=ids[-1];assert g[last]==(1+(last*2==D))*QQ(2*D-3*(last-2)-5,4)*P.get(last-2,0)
 norm=lambda a:max(map(abs,a.values()),default=QQ.zero)
 rows=[QQ.zero]*len(ids)
 for k in ids:
  e=weights[k]/ell(B);p={}
  for i in ids[:-1]:p[i]=(int(i==k)-e*B[i]-QQ(2*D-3*(i-2)-5,4)*p.get(i-2,0))/QQ(D-3*i-1,4)
  rows[0]+=abs(e)
  for j,i in enumerate(ids[:-1],1):rows[j]+=abs(p[i])
 actual=max(abs(eps),norm(P))/norm(h);worst=max(rows)
 out={'D':D,'h':{str(i):str(c) for i,c in h.items()},'ellH':str(ell(h)),'ellB':str(ell(B)),'epsilon':str(eps),'P':{str(i):str(c) for i,c in P.items()},'normH':float(norm(h)),'normP':float(norm(P)),'epsilon_float':float(eps),'actual_amplification':float(actual),'worst_amplification':float(worst),'ratio':float(actual/worst),'projection_cancellation':float(abs(ell(h))/sum(abs(weights[i]*h[i]) for i in ids))}
 print(json.dumps(out,indent=2),flush=True);return out
if __name__=='__main__':
 start=time.time()
 default=Path(__file__).resolve().parents[1]/'checkpoints/249/degree15.json'
 data=json.loads(Path(sys.argv[2] if len(sys.argv)>2 else default).read_text())
 assert data['degree']==N-2
 bd=list(map(qrat,data['boundary']));H=residual(bd,data['records']);out=analyze(H)
 Path('degree'+str(N)+'-residual.json').write_text(json.dumps(out,indent=2)+'\n')
