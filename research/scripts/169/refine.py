import numpy as np
from cycle import Step,unpack,vec,lstsq,brentq,LinearOperator,eigs
import sys
R=.95

def join(A,B,x,z):
 ys=np.linspace(-R,R,33);f=lambda y:A.eval(x,y)[2]+B.eval(y,z)[1];fs=[f(y) for y in ys];roots=[]
 for a,b,fa,fb in zip(ys[:-1],ys[1:],fs[:-1],fs[1:]):
  if fa*fb<0:
   y=brentq(f,a,b,xtol=1e-14);v=A.eval(x,y);w=B.eval(y,z);D=v[5]+w[3]
   if D>0 and v[4]<0 and w[4]<0:roots.append((y,v,w,D))
 if len(roots)!=1:raise ValueError('join')
 return roots[0]
def point(A,B,x,z):return (x,z,*join(A,B,x,z),*join(B,A,x,z))
def pts(pair,N,span):
 out=[]
 for x in np.linspace(-span,span,N):
  for z in np.linspace(-span,span,N):
   try:out.append(point(*pair,x,z))
   except ValueError:pass
 return out
def evalpts(pair,xy):return [point(*pair,x,z) for x,z,*_ in xy]
def cdef(pts):return np.array([[v[1]-V[1],w[2]-W[2]] for x,z,y,v,w,D,Y,V,W,E in pts]).ravel()
def dcomm(pts,n,u):
 a,b=unpack(u,n,R);d=[]
 for x,z,y,v,w,D,Y,V,W,E in pts:
  g=a.eval(x,y);h=b.eval(y,z);hh=b.eval(x,Y);gg=a.eval(Y,z);dy=-(g[2]+h[1])/D;dY=-(hh[2]+gg[1])/E
  d.append([g[1]+v[4]*dy-hh[1]-V[4]*dY,h[2]+w[4]*dy-gg[2]-W[4]*dY])
 return np.array(d).ravel()
def cycle(v,n,sign):
 s=Step(unpack(v,n,R),4,sign,n,R);t=Step(s.out,4,-sign,n,R);return s,t
def res(A):
 a,b,c=A.eval(0,0)[3:6];return (a+2*b+c)/(4*b)
def run(path,k,weight):
 a=np.load(path,allow_pickle=False);v=a['c'];n=int(np.sqrt(len(v)/2))-1;sg=int(a['sign']);s,t=cycle(v,n,sg)
 xy=[pts(p,13,.8) for p in (s.pair,s.out)];hold=[pts(p,12,.76) for p in (s.pair,s.out)];print('COUNTS',*[len(g) for g in xy+hold],flush=True)
 def metrics(s,t,v):
  f=vec(t.out)-v;c=np.concatenate([cdef(evalpts(p,g)) for p,g in zip((s.pair,s.out),xy)]);h=np.concatenate([cdef(evalpts(p,g)) for p,g in zip((s.pair,s.out),hold)]);return f,c,h
 def report(s,t,f,c,h):print('STATE',np.linalg.norm(f),np.max(abs(c)),np.max(abs(h)),res(s.pair[0]),res(s.out[0]),1/np.sqrt(s.area*t.area),s.r,s.t,t.r,t.t,flush=True)
 f,c,h=metrics(s,t,v);report(s,t,f,c,h);Q=[];F=[];C=[];u=f/np.linalg.norm(f)
 for _ in range(k):
  Q.append(u);p=s.matvec(u);w=t.matvec(p);F.append(u-w);C.append(np.r_[dcomm(xy[0],n,u),dcomm(xy[1],n,p)]);q=np.array(Q)
  for j in range(2):w-=q.T@(q@w)
  a=np.linalg.norm(w)
  if a<1e-13:break
  u=w/a
 Q,F,C=[np.array(x).T for x in (Q,F,C)];d=lstsq(np.vstack([F,weight*C,1e-3*np.eye(Q.shape[1])]),np.r_[f,-weight*c,np.zeros(Q.shape[1])],cond=1e-12)[0];dv=Q@d;old=np.linalg.norm(np.r_[f,weight*c]);print('LINEAR',np.linalg.norm(dv),np.linalg.norm(F@d-f),flush=True)
 for fac in [1,.5,.25,.125,.0625,.03125]:
  try:
   ss,tt=cycle(v+fac*dv,n,sg);vv=vec(ss.pair);ff,cc,hh=metrics(ss,tt,vv);score=np.linalg.norm(np.r_[ff,weight*cc]);print('TRY',fac,score,np.linalg.norm(ff),np.max(abs(cc)),np.max(abs(hh)),flush=True)
   if score<old and np.linalg.norm(ff)<np.linalg.norm(f):
    report(ss,tt,ff,cc,hh);np.savez_compressed('refined.npz',c=vv,sign=sg,R=R,fac=fac,metrics=[np.linalg.norm(ff),np.max(abs(cc)),np.max(abs(hh))],Q=Q,F=F,C=C,d=d,dv=dv,**{f'grid{i}':np.array([p[:2] for p in g]) for i,g in enumerate(xy+hold)});return
  except ValueError as e:print('REJECT',str(e),flush=True)
if __name__=='__main__':run(sys.argv[1],int(sys.argv[2]),float(sys.argv[3]))
