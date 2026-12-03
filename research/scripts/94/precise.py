from standard import *
import mpmath as mp,json
mp.mp.dps=45

def polish(p,q,kind,K,u):
 h=q//2;ph=mp.mpf(0) if kind==0 else (mp.mpf('.5') if q%2 else mp.mpf(p)/(2*q));idx=range(1,h+1 if q%2 else h) if kind==0 or q%2 else range(h);l,r=geom(p,q,kind)[1:];x=[mp.mpf(i*p%q)/q+ph for i in idx];u=list(map(mp.mpf,u));n=len(u);tw=2*mp.pi
 for itn in range(12):
  g=[(u[i-1] if i else l*u[0])-2*u[i]+(u[i+1] if i+1<n else r*u[-1])-K/tw*mp.sin(tw*(x[i]+u[i])) for i in range(n)];err=max(map(abs,g))
  if err<mp.mpf('1e-39'):break
  d=[-2-K*mp.cos(tw*(a+b)) for a,b in zip(x,u)];d[0]+=l;d[-1]+=r;v=[-a for a in g]
  for i in range(1,n):f=1/d[i-1];d[i]-=f;v[i]-=f*v[i-1]
  v[-1]/=d[-1]
  for i in range(n-2,-1,-1):v[i]=(v[i]-v[i+1])/d[i]
  u=[a+b for a,b in zip(u,v)]
 else:raise ValueError('mp convergence')
 if q%2:U=[mp.mpf(0)]+u+[-a for a in u[::-1]]
 elif kind==0:U=[mp.mpf(0)]+u+[mp.mpf(0)]+[-a for a in u[::-1]]
 else:U=u+[-a for a in u[::-1]]
 X=[mp.mpf(i*p%q)/q+ph+a for i,a in enumerate(U)];cs=[mp.cos(tw*a) for a in X];ss=[mp.sin(tw*a) for a in X];rho=mp.mpf(p)/q
 res=max(abs(U[i-1]-2*U[i]+U[(i+1)%q]-K/tw*ss[i]) for i in range(q));W=mp.fsum((rho+U[(i+1)%q]-U[i])**2/2-K/tw**2*cs[i] for i in range(q));dW=-mp.fsum(cs)/tw**2
 a=d=mp.mpf(1);b=c=mp.mpf(0)
 for co in cs:
  v=K*co;a,b,c,d=(1+v)*a+c,(1+v)*b+d,v*a+c,v*b+d
 # ordered periodic hull: order by unperturbed rational phase, including wrapping
 phases=[(mp.mpf(i*p%q)/q+ph)%1 for i in range(q)];ix=sorted(range(q),key=lambda i:phases[i]);xx=[phases[i]+U[i] for i in ix];order=min([xx[i+1]-xx[i] for i in range(q-1)]+[1+xx[0]-xx[-1]])
 return W,dW,(2-a-d)/4,res,order,itn

def run(m,ks):
 pq=[(p,q) for p,q in conv(m,19) if 25<=q<=14000];
 for p,q in pq:
  us=[None,None]
  for k in np.linspace(0,float(ks[0]),160):us=[solve(p,q,j,k,us[j]) for j in range(2)]
  for K in ks:
   try:
    us=[solve(p,q,j,float(K),us[j]) for j in range(2)];a,b=[polish(p,q,j,mp.mpf(K),us[j]) for j in range(2)];w=a[0]-b[0];dw=mp.sign(w)*(a[1]-b[1]);fmt=lambda x:mp.nstr(x,23);print(json.dumps(dict(m=m,p=p,q=q,K=K,w=fmt(abs(w)),dw=fmt(dw),R=[fmt(a[2]),fmt(b[2])],res=fmt(max(a[3],b[3])),order=fmt(min(a[4],b[4])),iters=[a[5],b[5]],lower=0 if w<0 else 1)),flush=True)
   except Exception as e:print('FAIL',m,p,q,K,e,flush=True)
if __name__=='__main__':run(int(sys.argv[1]),sys.argv[2:])
