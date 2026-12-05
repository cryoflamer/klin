import sys
import mpmath as m
iv=m.iv;iv.dps=int(sys.argv[1]) if len(sys.argv)>1 else 60
m.mp.dps=iv.dps+15
print("mpmath",m.__version__,"interval dps",iv.dps)
I=iv.mpf
k=I('.68')
def f(x):return x+x*x/2
def F(z):
 q,p=z;P=k*f(q)-p;assert lo(1+2*P)>0;d=iv.sqrt(1+2*P);a=k*(1+q)
 return iv.matrix([2*(d-1)-q,P]),iv.matrix([[2*a/d-1,-2/d],[a,-1]])
def fp(z):
 q,p=z;K=m.mpf('.68');P=K*f(q)-p;d=m.sqrt(1+2*P);a=K*(1+q)
 return m.matrix([2*(d-1)-q,P]),m.matrix([[2*a/d-1,-2/d],[a,-1]])
def asiv(z):return iv.matrix([[I(z[i,j]) for j in range(z.cols)] for i in range(z.rows)])
def mid(x):return (m.mpf(x._mpi_[0])+m.mpf(x._mpi_[1]))/2
def lo(x):return m.mpf(x._mpi_[0])
def hi(x):return m.mpf(x._mpi_[1])
def mag(x):return max(abs(lo(x)),abs(hi(x)))
def box(a,b):return I([a,b])
def sym(r):return box(-r,r)
def hull0(x):return box(min(lo(x),0),max(hi(x),0))
def inv(A):
 a,b,c,d=A[0,0],A[0,1],A[1,0],A[1,1];D=a*d-b*c
 assert lo(D)>0 or hi(D)<0
 return iv.matrix([[d,-b],[-c,a]])/D
def R(z):return iv.matrix([z[0],k*f(z[0])-z[1]])
def g(z):return z[1]-k*f(z[0])/2
def matmid(A):return m.matrix([[mid(A[i,j]) for j in range(A.cols)] for i in range(A.rows)])
c=(1-iv.sqrt(1+4*k))/2;ca=iv.sqrt((1+c)/2);sa=iv.sqrt((1-c)/2);ds=2/(2-c)
def audit(z):
 q,p=z;assert lo(1+2*p)>0;r=iv.sqrt(1+2*p);Y=q-r+1;d=ds*r*r;vt=-iv.sqrt(ds)*Y*sa/ca;h=1-(d+vt*vt)/2;vx=vt*ca-iv.sqrt(d)*sa;vy=vt*sa+iv.sqrt(d)*ca;b=sa*vx+ca*vy;rad=b*b+4*ca*ca*h;assert lo(rad)>0;T=(b+iv.sqrt(rad))/ca;T1=2*iv.sqrt(d)/ca
 margin=min(lo(h),lo(-vx),lo(T),lo(T1-T),lo(-sa*vx-ca*(vy-T)))
 assert margin>m.mpf('.1'),(q,p,margin)
 return margin
s0=m.mpf('.41633907395909822398399748939663419');slo=s0-m.mpf('1e-33');shi=s0+m.mpf('1e-33')
def shot(q):return g(F(iv.matrix([q,f(q)]))[0])
a0=shot(box(slo,slo));a1=shot(box(shi,shi));assert (lo(a0)>0 and hi(a1)<0) or (hi(a0)<0 and lo(a1)>0)
print('root bracket',m.nstr(lo(a0),8),m.nstr(hi(a1),8))
q=box(slo,shi);s=iv.matrix([q,f(q)])
Z=s;orbit=[]
for _ in range(3):
 orbit.append(Z);audit(Z);Z,_=F(Z)
assert hi(orbit[1][0])<lo(s[0]) or lo(orbit[1][0])>hi(s[0])
z=m.matrix([s0,f(s0)]);M=m.eye(2)
for _ in range(3):z,J=fp(z);M=J*M
val,vec=m.eig(M);idx=max(range(2),key=lambda i:val[i]);lam=val[idx];u=vec[:,idx];u=u/m.norm(u);u=u if u[0]<0 else -u;v=vec[:,1-idx];v=v/m.norm(v)
B=asiv(m.matrix([[u[0],v[0]],[u[1],v[1]]]))
Bi=inv(B)
r=m.mpf('2e-12');eta=m.mpf('2e-7')
z=s+B*iv.matrix([sym(r),sym(r)]);J=iv.eye(2);minimum=m.inf
for _ in range(3):minimum=min(minimum,audit(z),audit(R(z)));z,A=F(z);J=A*J
D=Bi*J*B
a=I(lo(D[0,0]))-I(mag(D[0,1]))*I(eta)
b=I(mag(D[1,0]))+I(mag(D[1,1]))*I(eta)
contraction=I(mag(D[1,1]))+I(eta)*I(mag(D[0,1]))
print('cone',m.nstr(lo(a),12),m.nstr(hi(b/a),12),m.nstr(hi(contraction),12))
assert lo(a)>m.mpf('2.7') and hi(b/a)<eta and hi(contraction)<m.mpf('.38')
assert lo(D[0,0]+D[1,1])>2
# moving basis interval mean value; center approximate chosen from point map, compute rigorous residual
# each step encloses exact F(center + B*offset) by F(center)+DF(box)*B*offset
# change B to tangent-following orthogonal basis at center

def prop(x1,x2,n):
 assert -r<=x1<=x2<=r
 center=matmid(s+B*iv.matrix([box(x1,x2),I(0)]));C=asiv(center);A=B
 # initial center correction: use actual s, not center approximation
 off=inv(A)*(s-C)+iv.matrix([box(x1,x2),sym(hi(I(eta)*I(max(abs(x1),abs(x2)))))])
 # tangent in initial basis (graph slope)
 tangent=iv.matrix([I(1),sym(eta)])
 margin=m.inf
 for j in range(n):
  Z=C+A*iv.matrix([hull0(x) for x in off]); margin=min(margin,audit(Z),audit(R(Z)));_,J=F(Z);Fc,Jc=F(C)
  cen=matmid(Fc);Cnew=asiv(cen)
  w=matmid(Jc*A)[:,0];w=w/m.norm(w);Anew=asiv(m.matrix([[w[0],-w[1]],[w[1],w[0]]]))
  T=inv(Anew)*J*A
  off=inv(Anew)*(Fc-Cnew)+T*off
  tangent=T*tangent
  # normalize positive scalar (bound magnitude) to keep modest
  scale=mag(tangent[0]);assert scale>0 and m.isfinite(scale);tangent=tangent/I(scale)
  C,A=Cnew,Anew
 Z=C+A*off; tangent=A*tangent
 margin=min(margin,audit(Z),audit(R(Z)))
 assert margin>m.mpf("0.037")
 return Z,tangent,margin
x=m.mpf('1.3621306966664057474175130020705765e-12');dx=x*m.mpf('3e-6');N=101
ends=[]
for xx in [x-dx,x+dx]:
 Z,T,margin=prop(xx,xx,N);G=g(Z);ends.append(G);print('endpoint',m.nstr(lo(G),12),m.nstr(hi(G),12))
assert (hi(ends[0])<0 and lo(ends[1])>0) or (lo(ends[0])>0 and hi(ends[1])<0)
Z,T,margin=prop(x-dx,x+dx,N)
det=T[0]*(k*(1+Z[0])*T[0]-2*T[1]);print('whole q',m.nstr(lo(Z[0]),17),m.nstr(hi(Z[0]),17));print('whole p',m.nstr(lo(Z[1]),17),m.nstr(hi(Z[1]),17));print('det',m.nstr(lo(det),12),m.nstr(hi(det),12));print('margin',m.nstr(min(margin,minimum),12))
assert lo(det)>m.mpf("-.656") and hi(det)<m.mpf("-.224")
assert lo(Z[0])>m.mpf("-.7670060") and hi(Z[0])<m.mpf("-.7670058")
assert lo(Z[1])>m.mpf("-.1607714") and hi(Z[1])<m.mpf("-.1607713")
for o in orbit:
 assert hi(o[1])<lo(Z[1]) or lo(o[1])>hi(Z[1]) or hi(o[0])<lo(Z[0]) or lo(o[0])>hi(Z[0])
print('PASS')
