import numpy as np
from scipy.linalg import solve
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'116'))
sys.path.insert(0,'/tmp/klin116')
from tail import segment,orbit,partition,KS,TW

def pot(x,K):
    return K/TW**2*(1-np.cos(TW*x)),K/TW*np.sin(TW*x),K*np.cos(TW*x),-K*TW*np.sin(TW*x)

class Central:
    def __init__(self,T,K):
        self.T=T; self.K=K; h=np.arccosh(1+K/2); j=np.arange(1,T)
        self.P=np.column_stack([np.sinh((T-j)*h),np.sinh(j*h)])/np.sinh(T*h)
        self.Q=np.sinh(h)*np.array([[1/np.tanh(T*h),-1/np.sinh(T*h)],[-1/np.sinh(T*h),1/np.tanh(T*h)]])
        H=np.diag(np.full(T-1,2+K))-np.diag(np.ones(T-2),1)-np.diag(np.ones(T-2),-1)
        self.inv=solve(H,np.eye(T-1),assume_a='pos')
    def obs(self,e,mode):
        K=self.K;P=self.P;u=P@e; val,g,H=self.Q@e@e/2,self.Q@e,self.Q.copy()
        # exact half endpoint potentials; replace only internal potential
        v,f,k,_=pot(e,K);val+=np.sum(v-K*e**2/2)/2;g+=(f-K*e)/2;H+=np.diag((k-K)/2)
        if mode=='lin':return val,g,H
        if mode=='quartic':
            D=-K*TW**2*u**4/24;D1=-K*TW**2*u**3/6;D2=-K*TW**2*u**2/2;D3=-K*TW**2*u
        else:
            D,D1,D2,D3=pot(u,K);D-=K*u*u/2;D1-=K*u;D2-=K
        val+=sum(D);g+=P.T@D1;H+=P.T@(D2[:,None]*P)
        if mode=='relax':
            r=self.inv@D1;J=D2[:,None]*P
            val-=D1@r/2;g-=J.T@r;H-=J.T@self.inv@J+P.T@((r*D3)[:,None]*P)
        return val,g,H

class Hybrid:
    def __init__(self,N,l,K,mode):
        self.N=N;self.l=l;self.K=K;self.mode=mode;self.c=Central(N-2*l,K);self.n=2*l+2
        self.bonds=[(i,i+1) for i in range(self.n-1) if i!=l]
    def obs(self,v):
        l=self.l;K=self.K;g=np.zeros(self.n);H=np.zeros((self.n,self.n));val=0.
        for i,j in self.bonds:
            z=v[j]-v[i];U,f,k,_=pot(v[[i,j]],K);val+=z*z/2+sum(U)/2;g[[i,j]]+=np.array([-z,z])+f/2;H[np.ix_([i,j],[i,j])]+=np.array([[1.,-1.],[-1.,1.]])+np.diag(k/2)
        idx=[l,l+1];w,f,k=self.c.obs(v[idx],self.mode);val+=w;g[idx]+=f;H[np.ix_(idx,idx)]+=k
        return val,g,H
    def run(self,a,b):
        a-=1;b-=1;N=self.N;l=self.l;h=np.arccosh(1+self.K/2);j=np.r_[np.arange(l+1),np.arange(N-l,N+1)];v=(a*np.sinh((N-j)*h)+b*np.sinh(j*h))/np.sinh(N*h)
        for it in range(50):
            W,g,H=self.obs(v);r=g[1:-1];err=max(abs(r),default=0)
            if err<2e-14:break
            step=solve(H[1:-1,1:-1],-r,assume_a='sym')
            for f in 2.**-np.arange(25):
                w=v.copy();w[1:-1]+=f*step
                if max(abs(self.obs(w)[1][1:-1]))<err:break
            else:raise ValueError('damping')
            v=w
        else:raise ValueError('iterations')
        ix=[0,len(v)-1];H0=H[np.ix_(ix,ix)];B=H[1:-1,:][:,ix];H0-=B.T@solve(H[1:-1,1:-1],B,assume_a='sym') if l else 0
        # undo symmetric endpoint gauge to match original L
        U,Up,Upp,_=pot(np.array([a,b]),self.K);W+=(U[0]-U[1])/2;G=g[ix]+np.array([Up[0],-Up[1]])/2;H0+=np.diag([Upp[0],-Upp[1]])/2
        return W,G,H0,max(abs(v[l:l+2])),err

def exact(a,b,N,K):
    r=segment(a,b,N,K);return float(r[0]),np.array(r[1:3]),np.array([[r[3],r[5]],[r[5],r[4]]]),r[7]

def run():
    print('m N l mode count maxW maxG maxH maxCrel rmsCrel maxu maxres',flush=True)
    for m,K in enumerate(KS,4):
        # distinct endpoint pairs from critical orbit events and independent grid
        samples={m:[],m+1:[]}
        for p,q in [(m,m*m+1),(m*m+1,m**3+2*m)]:
            for j in range(2):
                X=orbit(p,q,j,K);ids,ns=partition(X,p,.5);E=np.r_[X,X+p]
                for i,N in zip(ids,ns):
                    a=X[i]%1;b=a+E[i+N]-X[i];samples[N].append((a,b))
        for N,pairs in samples.items():
            pairs=sorted(pairs);pairs=pairs[::max(1,len(pairs)//16)];pairs+= [(a,1+b) for a in [.50,.65,.80] for b in [.50,.65,.80]]
            ref=[]
            for a,b in pairs:
                try:r=exact(a,b,N,K)
                except ValueError:continue
                if min(np.diff(r[3]))<=0:continue
                ref.append((a,b,r))
            for l in range(min(3,(N-2)//2)+1):
                for mode in ['lin','quartic','defect','relax']:
                    hy=Hybrid(N,l,K,mode);stats=[]
                    for a,b,(W,g,H,x) in ref:
                        try:w,v,h,u,res=hy.run(a,b)
                        except ValueError:continue
                        stats.append([abs(w-W),max(abs(v-g)),max(abs(h-H).flat),abs((h[0,1]-H[0,1])/H[0,1]),u,res])
                    S=np.array(stats);print(m,N,l,mode,len(stats),*np.max(S[:,:4],axis=0),np.sqrt(np.mean(S[:,3]**2)),*np.max(S[:,4:],axis=0),flush=True)
if __name__=='__main__':run()
