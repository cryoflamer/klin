from direct import *
from time import monotonic

def orbit(p,x,vs,steps):
 F,G,l,r=p.decode(x)
 a=x[:p.K*p.M].reshape(p.M,p.K);b=a if p.sym else x[p.n:p.n+p.K*p.M].reshape(p.M,p.K)
 B=vs[:,None]*chebvander(2*vs-1,p.M-1);F=B@a;G=B@b;F[:,0]+=1;G[:,0]+=1
 alpha=phi+p.T*vs/2;ang=np.full(len(vs),.271828);rho=np.sqrt(vs)
 def target(ang):
  u=np.sum(F*np.cos(ang[:,None]*p.k),axis=1);w=np.sum(G*np.cos((ang+alpha)[:,None]*p.k),axis=1);return rho*u,rho*(w-c*u)/s
 def step(X,Y,coef):
  xx=c*X+s*Y;return xx,-s*X+c*Y+xx**3*chebval(2*xx**2-1,coef)
 X,Y=target(ang);mx=np.zeros(len(vs));out={}
 for j in range(1,max(steps)+1):
  X,Y=step(X,Y,r);X,Y=step(X,Y,l);xx,yy=target(ang+2*alpha*j);mx=np.maximum(mx,np.hypot(X-xx,Y-yy))
  if j in steps:out[j]=mx.copy()
 return out
if __name__=='__main__':
 for T in [.08,.15,.3]:
  for K,M,P in [(10,9,9),(15,12,12)]:
   t=monotonic();p=Problem(T,K,M,P,nv=2*M+4,na=8*K+4);res=p.fit();q=Problem(T,K,M,P,83,193,hold=True);print(T,K,M,P,res.status,res.nfev,'train',p.stats(res.x),'hold',q.stats(res.x),'geom',q.geometry(res.x),'time',monotonic()-t,flush=True);np.save(f'fit_{T}_{K}.npy',res.x)
   if T==.08:
    vs=np.array([.1,.3,.5,.8,.95,(2*np.pi*3/20-2*phi)/T,(2*np.pi*4/25-2*phi)/T]);print('vs',vs,'orbit',orbit(p,res.x,vs,[100,1000,10000]),flush=True)
