import sys
import mpmath as m
iv=m.iv;iv.dps=int(sys.argv[1]) if len(sys.argv)>1 else 60
m.mp.dps=iv.dps+15
print("mpmath",m.__version__,"interval dps",iv.dps)
I=iv.mpf
k=I('1.5')
def asin(x):return iv.atan2(x,iv.sqrt(1-x*x))
def F(z):
 q,p=z; P=k*iv.sin(q)-p; assert lo(1-P**2)>0; d=iv.sqrt(1-P*P)
 return iv.matrix([2*asin(P)-q,P]),iv.matrix([[2*k*iv.cos(q)/d-1,-2/d],[k*iv.cos(q),-1]])
def fp(z):
 q,p=z; P=m.mpf('1.5')*m.sin(q)-p; d=m.sqrt(1-P*P)
 return m.matrix([2*m.asin(P)-q,P]),m.matrix([[3*m.cos(q)/d-1,-2/d],[m.mpf('1.5')*m.cos(q),-1]])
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
def R(z):return iv.matrix([-z[0],z[1]-k*iv.sin(z[0])])
def matmid(A):return m.matrix([[mid(A[i,j]) for j in range(A.cols)] for i in range(A.rows)])
def audit(z):
 q,p=z;assert lo(1-p**2)>0;Q=iv.sqrt(1-p*p); V=iv.matrix([-iv.cos(q),-iv.sin(q)]);N=iv.matrix([-V[1],V[0]]);w=iv.matrix([-k,I(0)])+p*N-Q*V
 h=1-w[0]**2-w[1]**2;B=w[0]*V[0]+w[1]*V[1];L=-B+iv.sqrt(B*B+h)
 assert lo(h)>0 and lo(L)>0 and lo(2*Q-L)>0,(h,L,2*Q-L)
 return min(lo(h),lo(L),lo(2*Q-L))
s0=m.mpf('-.59074960540971256187161274414737745470563')
# root bracket: finite binary point endpoints, same enclosure for root
slo=s0-m.mpf('1e-38');shi=s0+m.mpf('1e-38')
def twice(q):return F(F(iv.matrix([q,I(0)]))[0])[0][0]
assert lo(twice(box(slo,slo)))>0>hi(twice(box(shi,shi)))
print('root bracket signs +,-')
s=iv.matrix([box(slo,shi),I(0)])
# Regularity along the root bracket and distinctness from its first image.
Z=s; orbit=[]
for _ in range(5):
 orbit.append(Z);audit(Z);Z,_=F(Z)
assert hi(orbit[1][0])<lo(s[0])
z=m.matrix([s0,0]);M=m.eye(2)
for _ in range(5):z,J=fp(z);M=J*M
val,vec=m.eig(M);idx=max(range(2),key=lambda i:val[i]);lam=val[idx];u=vec[:,idx];u=u/m.norm(u);u=u if u[0]>0 else -u;v=vec[:,1-idx];v=v/m.norm(v)
B=asiv(m.matrix([[u[0],v[0]],[u[1],v[1]]]))
Bi=inv(B)
# interval local G derivative (coordinate basis)
r=m.mpf('1e-12');eta=m.mpf('0.000001')
z=s+B*iv.matrix([sym(r),sym(r)]);J=iv.eye(2);minimum=m.inf
for _ in range(5):minimum=min(minimum,audit(z),audit(R(z)));z,A=F(z);J=A*J
D=Bi*J*B
print('local G checked')
a=I(lo(D[0,0]))-I(mag(D[0,1]))*I(eta)
b=I(mag(D[1,0]))+I(mag(D[1,1]))*I(eta)
contraction=I(mag(D[1,1]))+I(eta)*I(mag(D[0,1]))
print("cone",m.nstr(lo(a),12),m.nstr(hi(b/a),12),m.nstr(hi(contraction),12))
assert lo(a)>m.mpf("4.89") and hi(b/a)<eta and hi(contraction)<m.mpf("0.205")
assert lo(D[0,0]+D[1,1])>2 and minimum>m.mpf("0.037")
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
# CODE-005 extra=9 N100, approximate center is only a choice of seed
x=m.mpf('1e-7')/lam**9*m.mpf('4.16507070385956060877858488910964414106456')
print('seed center',m.nstr(x,17))
for dt in ['-0.00001','0.00001']:
 xx=x+m.mpf(dt)*m.mpf('1e-7')/lam**9
 Z,T,margin=prop(xx,xx,100); print('endpoint',dt,m.nstr(lo(Z[0]),12),m.nstr(hi(Z[0]),12)); assert hi(Z[0])<m.mpf('-1e-7') if dt.startswith('-') else lo(Z[0])>m.mpf('1e-7')
Z,T,margin=prop(x-m.mpf('0.00001')*m.mpf('1e-7')/lam**9,x+m.mpf('0.00001')*m.mpf('1e-7')/lam**9,100)
det=T[0]*(2*T[1]-k*T[0]);print('whole p',m.nstr(lo(Z[1]),17),m.nstr(hi(Z[1]),17));print('det',m.nstr(lo(det),12),m.nstr(hi(det),12));print('margin',m.nstr(min(margin,minimum),12));assert lo(det)>m.mpf('-.602') and hi(det)<m.mpf('-.593');assert lo(Z[1])>m.mpf('.62633260') and hi(Z[1])<m.mpf('.62633296')
for o in orbit:
 assert hi(o[1])<lo(Z[1]) or lo(o[1])>hi(Z[1])
print("PASS")
