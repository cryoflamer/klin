import sys
import mpmath as m
iv=m.iv;iv.dps=int(sys.argv[1]) if len(sys.argv)>1 else 60
m.mp.dps=iv.dps+15
I=iv.mpf
lo=lambda x:m.mpf(x._mpi_[0]);hi=lambda x:m.mpf(x._mpi_[1]);mag=lambda x:max(abs(lo(x)),abs(hi(x)))
def box(a,b):return I([a,b])
def sym(r):return box(-r,r)
def hull0(x):return box(min(lo(x),0),max(hi(x),0))
def mid(x):return (lo(x)+hi(x))/2
def matmid(A):return m.matrix([[mid(A[i,j]) for j in range(A.cols)] for i in range(A.rows)])
def asiv(z):return iv.matrix([[I(z[i,j]) for j in range(z.cols)] for i in range(z.rows)])
def inv(A):
 a,b,c,d=A[0,0],A[0,1],A[1,0],A[1,1];D=a*d-b*c
 assert lo(D)>0 or hi(D)<0
 return iv.matrix([[d,-b],[-c,a]])/D
f=lambda q:q+q*q/2
# Exact rational endpoints centered at 17/25: radius 10^-exponent
exponent=int(sys.argv[2]) if len(sys.argv)>2 else 9
mode=sys.argv[3] if len(sys.argv)>3 else "affine"
assert mode in ("affine","shifted") and exponent>=8
k=I(17)/25+I([-1,1])/I(10)**exponent
K=I(17)/25
def phases(K):
 D=K*(4*K-3)**2-2; w=iv.sqrt((K-2)/D); dw=w/2*(1/(K-2)-(4*K-3)*(12*K-3)/D)
 a=(4*K-1)*w-1;b=(3-4*K)*w-1;da=4*w+(4*K-1)*dw;db=-4*w+(3-4*K)*dw
 return [iv.matrix([a,f(a)]),iv.matrix([b,(w*w-1)/2]),iv.matrix([a,(w*w-1)/2])],[iv.matrix([da,(1+a)*da]),iv.matrix([db,w*dw]),iv.matrix([da,w*dw])]
s,sp=phases(k);s0,sp0=phases(K)
# Exact map in deviations from the analytic periodic orbit, and partial parameter derivative.
def F(z,j,Kp=k,ss=s,sd=sp):
 q,p=z;qs,ps=ss[j%3];P0=ss[(j+1)%3][1];dqs=sd[j%3][0];dP0=sd[(j+1)%3][1]
 P=Kp*q*(1+qs+q/2)-p
 rad=1+2*(P0+P);assert lo(rad)>0
 d=iv.sqrt(rad);d0=iv.sqrt(1+2*P0);aa=Kp*(1+qs+q)
 Pk=q*(1+qs+q/2)+Kp*q*dqs
 Qk=4*Pk/(d+d0)-4*P*((dP0+Pk)/d+dP0/d0)/(d+d0)**2
 return iv.matrix([4*P/(d+d0)-q,P]),iv.matrix([[2*aa/d-1,-2/d],[aa,-1]]),iv.matrix([Qk,Pk])
def R(z):return iv.matrix([z[0],k*f(z[0])-z[1]])
def g(z):return z[1]-k*f(z[0])/2
c=(1-iv.sqrt(1+4*k))/2;ca=iv.sqrt((1+c)/2);sa=iv.sqrt((1-c)/2);ds=2/(2-c)
def audit(z):
 q,p=z;assert lo(1+2*p)>0;r=iv.sqrt(1+2*p);Y=q-r+1;d=ds*r*r;vt=-iv.sqrt(ds)*Y*sa/ca;h=1-(d+vt*vt)/2;vx=vt*ca-iv.sqrt(d)*sa;vy=vt*sa+iv.sqrt(d)*ca;b=sa*vx+ca*vy;rad=b*b+4*ca*ca*h;assert lo(rad)>0;T=(b+iv.sqrt(rad))/ca;T1=2*iv.sqrt(d)/ca
 margin=min(lo(h),lo(-vx),lo(T),lo(T1-T),lo(-sa*vx-ca*(vy-T)))
 assert margin>m.mpf('.1'),('physical',margin)
 return margin
assert hi(s[1][0])<lo(s[0][0]); assert lo(1+s[0][0])>0 and lo(1+2*s[1][1])>0
# Eigenvectors at midpoint only for choosing a fixed real basis.
k0=m.mpf(17)/25;w0=m.sqrt((k0-2)/(k0*(4*k0-3)**2-2));a0=(4*k0-1)*w0-1;b0=(3-4*k0)*w0-1
q0=[a0,b0,a0];d0=[w0,w0,1+a0];M=m.eye(2)
for q,d in zip(q0,d0):
 aa=k0*(1+q);M=m.matrix([[2*aa/d-1,-2/d],[aa,-1]])*M
val,vec=m.eig(M);idx=max(range(2),key=lambda i:val[i]);u=vec[:,idx];u=u/m.norm(u);u=u if u[0]<0 else -u;v=vec[:,1-idx];v=v/m.norm(v)
B=asiv(m.matrix([[u[0],v[0]],[u[1],v[1]]]));Bi=inv(B)
r=m.mpf('2e-12');eta=m.mpf('2e-7')
z=B*iv.matrix([sym(r),sym(r)]);J=iv.eye(2);minimum=m.inf
for j in range(3):
 zz=s[j]+z;minimum=min(minimum,audit(zz),audit(R(zz)));z,A,_=F(z,j);J=A*J
D=Bi*J*B
a1=I(lo(D[0,0]))-I(mag(D[0,1]))*I(eta);b1=I(mag(D[1,0]))+I(mag(D[1,1]))*I(eta);cc=I(mag(D[1,1]))+I(eta)*I(mag(D[0,1]))
print('mpmath',m.__version__,'dps',iv.dps,'radius 1e-%d'%exponent,mode,flush=True)
print('cone',m.nstr(lo(a1),12),m.nstr(hi(b1/a1),12),m.nstr(hi(cc),12),flush=True)
assert lo(a1)>m.mpf('2.7') and hi(b1/a1)<eta and hi(cc)<m.mpf('.38') and lo(D[0,0]+D[1,1])>2

def prop(x1,x2,n):
 assert -r<=x1<=x2<=r
 C=asiv(matmid(B*iv.matrix([box(x1,x2),I(0)])));A=B;V=iv.matrix([I(0),I(0)])
 delta=I([-1,1])/I(10)**exponent
 off=-inv(A)*C+iv.matrix([box(x1,x2),sym(hi(I(eta)*I(max(abs(x1),abs(x2)))))])
 tangent=iv.matrix([I(1),sym(eta)]);margin=m.inf
 for j in range(n):
  Z=C+V*delta+A*iv.matrix([hull0(x) for x in off]);zz=s[j%3]+Z; margin=min(margin,audit(zz),audit(R(zz)));_,J,L=F(Z,j);Fc,Jc,Lc=F(C,j,K,s0,sp0) if mode=="affine" else F(C,j)
  Cnew=asiv(matmid(Fc));Vnew=asiv(matmid(Jc*V+Lc)) if mode=="affine" else V;v=matmid(Jc*A)[:,0];v=v/m.norm(v);Anew=asiv(m.matrix([[v[0],-v[1]],[v[1],v[0]]]))
  T=inv(Anew)*J*A
  correction=(J*V+L-Vnew)*delta if mode=="affine" else iv.matrix([I(0),I(0)])
  off=inv(Anew)*(Fc-Cnew+correction)+T*off;tangent=T*tangent
  scale=mag(tangent[0]);assert scale>0 and m.isfinite(scale);tangent=tangent/I(scale);C,A,V=Cnew,Anew,Vnew
 Z=s[n%3]+C+V*delta+A*off;tangent=A*tangent;margin=min(margin,audit(Z),audit(R(Z)))
 return Z,tangent,margin
x=m.mpf('1.3621306966664057474175130020705765e-12');dx=x*m.mpf('3e-6');N=101
ends=[]
for xx in [x-dx,x+dx]:
 Z,T,margin=prop(xx,xx,N);G=g(Z);ends.append(G);print('endpoint',m.nstr(lo(G),12),m.nstr(hi(G),12),flush=True)
assert (hi(ends[0])<0 and lo(ends[1])>0) or (lo(ends[0])>0 and hi(ends[1])<0), 'signs'
Z,T,margin=prop(x-dx,x+dx,N);det=T[0]*(k*(1+Z[0])*T[0]-2*T[1]);print('whole q',m.nstr(lo(Z[0]),17),m.nstr(hi(Z[0]),17));print('whole p',m.nstr(lo(Z[1]),17),m.nstr(hi(Z[1]),17));print('det',m.nstr(lo(det),12),m.nstr(hi(det),12));print('margin',m.nstr(min(margin,minimum),12))
assert lo(det)>m.mpf("-.66") and hi(det)<m.mpf("-.21")
assert min(margin,minimum)>m.mpf(".1777")
assert lo(Z[0])>m.mpf("-.7670060") and hi(Z[0])<m.mpf("-.7670058")
assert lo(Z[1])>m.mpf("-.1607714") and hi(Z[1])<m.mpf("-.1607713")
for o in s:
 assert hi(o[1])<lo(Z[1]) or lo(o[1])>hi(Z[1]) or hi(o[0])<lo(Z[0]) or lo(o[0])>hi(Z[0])
print('PASS')
