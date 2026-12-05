import mpmath as m
m.mp.dps=70;k=m.mpf('.68')
f=lambda q:q+q*q/2
X=lambda p:m.sqrt(1+2*p)-1

def F(z):
 q,p=z;P=k*f(q)-p;d=m.sqrt(1+2*P);a=k*(1+q)
 return m.matrix([2*X(P)-q,P]),m.matrix([[2*a/d-1,-2/d],[a,-1]])
def trace(z,n):
 M=m.eye(2);path=[z]
 for _ in range(n):z,J=F(z);M=J*M;path.append(z)
 return z,M,path
R=lambda z:m.matrix([z[0],k*f(z[0])-z[1]])
g=lambda z:z[1]-k*f(z[0])/2
s0=m.findroot(lambda q:g(F(m.matrix([q,f(q)]))[0]),m.mpf('.41633907396'));s=m.matrix([s0,f(s0)]);_,M,orb=trace(s,3);tr=M[0,0]+M[1,1];mu=(tr+m.sqrt(tr**2-4))/2;v=m.matrix([M[0,1],mu-M[0,0]]);v/=m.norm(v);v=v if v[0]<0 else -v
c=(1-m.sqrt(1+4*k))/2;ca=m.sqrt((1+c)/2);sa=m.sqrt((1-c)/2);ds=2/(2-c)
def audit(z):
 q,p=z;r=m.sqrt(1+2*p);Y=q-r+1;d=ds*r*r;vt=-m.sqrt(ds)*Y*sa/ca;h=1-(d+vt*vt)/2;vx=vt*ca-m.sqrt(d)*sa;vy=vt*sa+m.sqrt(d)*ca;b=sa*vx+ca*vy;T=(b+m.sqrt(b*b+4*ca*ca*h))/ca;T1=2*m.sqrt(d)/ca
 # independent reflection using incoming components at other wall; outgoing tangent preserved, normal reflected
 vn= -sa*vx-ca*(vy-T); vt2=-ca*vx+sa*(vy-T);r2=vn/m.sqrt(ds);Y2=-vt2/(m.sqrt(ds)*sa/ca);p2=(r2*r2-1)/2;q2=r2-1+Y2;zz,_=F(z)
 return min(h,-vx,T,T1-T,vn),max(abs(q2-zz[0]),abs(p2-zz[1]))
ss=lambda x:m.nstr(x,35)
print('s',list(map(ss,s)),'mu',ss(mu),'v',list(map(ss,v)),'closure',ss(m.norm(orb[-1]-s)), 'alpha',ss(m.degrees(m.acos(c)/2)))
t=m.mpf('1.1256657646309792')
for j in [0,3,6,9,12]:
 eps=m.mpf('1e-8')/mu**j;N=74+3*j
 t=m.findroot(lambda t:g(trace(s+eps*t*v,N)[0]),(t-m.mpf('1e-5'),t+m.mpf('1e-5')),tol=m.mpf('1e-55'))
 z,B,path=trace(s+eps*t*v,N);u=B*v;u/=m.norm(u);w=m.matrix([[1,0],[k*(1+z[0]),-1]])*u;det=u[0]*w[1]-u[1]*w[0];a=abs(det)/m.norm(w);aud=[audit(o) for o in path+list(map(R,path))+orb];print(j,N,ss(t),list(map(ss,z)),'sin',ss(a),'margin',ss(min(x[0] for x in aud)),'err',ss(max(x[1] for x in aud)),'dist',ss(min(m.norm(z-o) for o in orb)), 'seed',ss(eps*t),flush=True)
