import mpmath as m,json,sys
m.mp.dps=65
K=m.mpf('1.1813714997082354');f=lambda q:q+q*q/2;Phi=lambda q:q*q/2+q**3/6
F=lambda q,p:(2*(m.sqrt(1+2*(K*f(q)-p))-1)-q,K*f(q)-p)
R=lambda z,r:(z[0],K*f(z[0])-z[1]) if r==1 else (2*(m.sqrt(1+2*z[1])-1)-z[0],z[1])
gfix=lambda z,r:z[1]-K*f(z[0])/2 if r==1 else z[1]-f(z[0])
config={17:(2,'.5119663357275047309871819383472199',[(376,2,'-2.286452915579431572898242e-8'),(384,1,'-1.608195005830000400371536e-8')]),72:(1,'.6691519893237438587434978172471127',[(1324,2,'1.0729744778062867598360950578128086e-9'),(1288,2,'1.6377849708051278647409788338613458e-9')])}
g=lambda q:q**3;gp=lambda q:3*q*q;G=lambda q:q**4/4
D=lambda z,Z:m.matrix([[2*K*(1+z[0])/(1+(z[0]+Z[0])/2)-1,-2/(1+(z[0]+Z[0])/2)],[K*(1+z[0]),-1]])
def forcing(z,Z):
 q=z[0];mid=(q+Z[0])/2;return m.matrix([2*(K*g(q)-g(mid))/(1+mid),K*g(q)])
def dD(z,Z,dz,dZ):
 q=z[0];mid=(q+Z[0])/2;a=K*(1+q);b=1+mid;da=K*(dz[0]+gp(q));db=(dz[0]+dZ[0])/2+gp(mid)
 return m.matrix([[2*da/b-2*a*db/b**2,2*db/b**2],[da,0]])
def setup(n):
 kind,rt,_=config[n];seed=lambda t:(m.sqrt(1+2*t)-1,t) if kind==2 else (t,K*f(t)/2)
 def shot(t):
  z=seed(t)
  for _ in range(n//2):z=F(*z)
  return gfix(z,1)
 rt=m.findroot(shot,(m.mpf(rt),m.mpf(rt)+m.mpf('1e-12')),tol=m.mpf('1e-58'))
 s=m.matrix(seed(rt));z=tuple(s);M=m.eye(2);w=m.zeros(2,1);orb=[z]
 for _ in range(n):
  Z=F(*z);J=D(z,Z);M=J*M;w=J*w+forcing(z,Z);orb.append(Z);z=Z
 assert m.norm(m.matrix(z)-s)<m.mpf('1e-50')
 ds=m.lu_solve(m.eye(2)-M,w);dz=ds;B=m.eye(2);dM=m.zeros(2)
 for z,Z in zip(orb,orb[1:]):
  J=D(z,Z);dZ=J*dz+forcing(z,Z);dM=dD(z,Z,dz,dZ)*B+J*dM;B=J*B;dz=dZ
 assert m.norm(dz-ds)<m.mpf('1e-47')
 tr=M[0,0]+M[1,1];mu=(tr+m.sqrt(tr*tr-4))/2;dmu=(dM[0,0]+dM[1,1])/(1-1/mu**2)
 v=m.matrix([M[0,1],mu-M[0,0]]);dv=m.matrix([dM[0,1],dmu-dM[0,0]]);norm=m.norm(v);v/=norm;dv=(dv-v*m.fdot(v,dv))/norm
 if v[0]<0:v=-v;dv=-dv
 assert m.norm((M-mu*m.eye(2))*dv+(dM-dmu*m.eye(2))*v)<m.mpf('1e-47')
 return s,mu,v,ds,dv

def path(s,v,t,J):
 z=tuple(s+t*v);seq=[z]
 for _ in range(J):z=F(*z);seq.append(z)
 return seq

def tangent(seq,ds,dv,v,t,J,r):
 w=ds+t*dv;u=v.copy()
 for z,Z in zip(seq[:J],seq[1:J+1]):
  j=D(z,Z);w=j*w+forcing(z,Z);u=j*u
 q,p=seq[J];factor=K/2 if r==1 else 1
 dt=-(w[1]-factor*((1+q)*w[0]+g(q)))/(u[1]-factor*(1+q)*u[0])
 d0=ds+t*dv+dt*v;dz=d0
 for z,Z in zip(seq,seq[1:]):dz=D(z,Z)*dz+forcing(z,Z)
 return d0,dz,dt

def chord(a,b):return (a[1]+b[1])*(b[0]-a[0])/2

def E(a,b,da,db):return ((b[1]-a[1])*(da[0]+db[0])-(b[0]-a[0])*(da[1]+db[1]))/2

def run(n):
 s,mu,v,ds,dv=setup(n);print('orbit',n,m.nstr(mu,20),flush=True)
 results=[]
 for extra in [0,2,4,6]:
  paths=[];diffs=[];seeds=[];T=2*(max(x[0] for x in config[n][2])+extra*n)
  for J,r,t0 in config[n][2]:
   J+=extra*n;guess=m.mpf(t0)/mu**extra
   t=m.findroot(lambda t:gfix(path(s,v,t,J)[-1],r),(guess*(1-m.mpf('1e-5')),guess*(1+m.mpf('1e-5'))),tol=m.mpf('1e-56'))
   half=path(s,v,t,J);assert abs(gfix(half[-1],r))<m.mpf('1e-46')
   seq=half+[R(z,r) for z in half[-2::-1]]
   while len(seq)<T+1:seq.append(F(*seq[-1]))
   d0,dT,dt=tangent(seq,ds,dv,v,t,J,r)
   paths.append(seq);diffs.append((d0,dT));seeds.append({'J':J,'r':r,'t':list(t._mpf_),'dt':list(dt._mpf_)})
  a,b=paths;(da0,daT),(db0,dbT)=diffs
  A=m.fsum(2*(Phi((y[0]+Y[0])/2)-Phi((x[0]+X[0])/2))-K*(Phi(y[0])-Phi(x[0])) for x,X,y,Y in zip(a,a[1:],b,b[1:]))+chord(a[0],b[0])-chord(a[-1],b[-1])
  raw=m.fsum(2*(G((y[0]+Y[0])/2)-G((x[0]+X[0])/2))-K*(G(y[0])-G(x[0])) for x,X,y,Y in zip(a,a[1:],b,b[1:]))
  boundary=E(a[-1],b[-1],daT,dbT)-E(a[0],b[0],da0,db0);response=raw+boundary
  row={'n':n,'extra':extra,'A':list(A._mpf_),'raw':list(raw._mpf_),'boundary':list(boundary._mpf_),'response':list(response._mpf_),'normalized':list((response/A)._mpf_),'seeds':seeds}
  results.append(row);print(n,extra,*[m.nstr(z,17) for z in (A,raw,boundary,response,response/A)],flush=True)
  with open('/tmp/c23-'+str(n)+'.json','w') as out:json.dump(results,out,separators=(',',':'));out.write('\n')
if __name__=='__main__':run(int(sys.argv[1]))
