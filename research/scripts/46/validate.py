from experiment import *
from scipy.special import eval_laguerre

def validate(b,dual,K,dx,nu=3001):
 data=np.load('fit_'+str(b)+'_16_'+str(dual)+'.npz');c,vec,ev=(data[k] for k in ['c','vec','ev']);M=16;N=vec.shape[0]
 x=np.linspace(-32,32,round(64/dx)+1);dx=x[1]-x[0];G=np.empty((len(x),K));G[:,0]=np.pi**(-.25)*np.exp(-x*x/2);G[:,1]=np.sqrt(2)*x*G[:,0]
 for n in range(1,K-1):G[:,n+1]=np.sqrt(2/(n+1))*x*G[:,n]-np.sqrt(n/(n+1))*G[:,n-1]
 u=np.linspace(0,15,nu);du=u[1]-u[0];wt=2*u*np.exp(-u*u/2)*du;wt[[0,-1]]*=.5
 profiles=np.stack([eval_laguerre(m,u*u) for m in range(M)],axis=1);cp=c[:M];cq=c[M:] if dual else np.zeros(M)
 coeff=wt[:,None]*(profiles@np.column_stack((cp,cq)))
 # integrate on a uniform grid in sqrt(t), trapezoidal error checked by doubling u resolution separately below
 corrections=np.empty((len(x),2))
 for start in range(0,len(x),256):corrections[start:start+256]=np.cos(np.sqrt(2)*x[start:start+256,None]*u)@coeff
 eps=np.sqrt(b*55/7);L=corrections[:,0].copy();R=corrections[:,1].copy()
 for r,(a,bb) in enumerate(zip(A,B),1):L+=bb*eps**r*(np.sqrt(2)*x)**(r+2);R+=a*eps**r*(np.sqrt(2.5)*x)**(r+2)
 rot=np.exp(-1j*angle*np.arange(K));D=np.exp(-1j*theta*(np.arange(K)+.5));q_in=G[:,:N]@(rot[:N,None]*vec);q_out=np.exp(1j*R)[:,None]*q_in
 co=dx*G.T@q_out;leak=np.linalg.norm(q_out-G@co,axis=0)*np.sqrt(dx)
 out=np.exp(1j*L)[:,None]*(G@((D*rot.conj())[:,None]*co));target=G[:,:N]@(vec*ev)
 err=np.linalg.norm(out-target,axis=0)*np.sqrt(dx)
 print('grid',b,dual,K,dx,nu,'right leakage',max(leak),'final error',max(err),'sum',max(leak+err),flush=True)
for b in (1e-5,1e-4):
 for dual in (False,True):
  for K,dx in ((256,.01),(384,.005)):validate(b,dual,K,dx,3001 if K==256 else 6001)
