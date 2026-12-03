import core
from core import *

class Higher(Central):
    def obs(self,e,mode):
        if mode!='higher':return super().obs(e,mode)
        W,g,H=super().obs(e,'relax');K=self.K;P=self.P;u=P@e
        _,D1,D2,D3=pot(u,K);D1-=K*u;D2-=K;D4=-K*TW**2*np.cos(TW*u)
        r=self.inv@D1;R=self.inv@(D2[:,None]*P)
        W+=np.sum(D2*r*r)/2
        g+=P.T@(D3*r*r)/2+R.T@(D2*r)
        B=P.T@((D3*r)[:,None]*R)
        H+=P.T@((D4*r*r/2+D3*(self.inv@(D2*r)))[:,None]*P)+B+B.T+R.T@(D2[:,None]*R)
        return W,g,H

if __name__=='__main__':
    # independent derivative checks on central expression
    err=[]
    for K in KS:
        for T in [2,3,4,8]:
            c=Higher(T,K);e=np.array([-.12,.17]);w,g,H=c.obs(e,'higher');eps=1e-5
            vals=[(c.obs(e+z,'higher'),c.obs(e-z,'higher')) for z in eps*np.eye(2)]
            gf=np.array([(a[0]-b[0])/(2*eps) for a,b in vals]);hf=np.column_stack([(a[1]-b[1])/(2*eps) for a,b in vals]);err.append([max(abs(gf-g)),max(abs(hf-H).flat)])
    print('derivative max',np.max(err,axis=0),flush=True)
    core.Central=Higher
    for m,K in enumerate(KS,4):
        samples={m:[],m+1:[]}
        for p,q in [(m,m*m+1),(m*m+1,m**3+2*m)]:
            for j in range(2):
                X=orbit(p,q,j,K);ids,ns=partition(X,p,.5);E=np.r_[X,X+p]
                for i,N in zip(ids,ns):
                    a=X[i]%1;b=a+E[i+N]-X[i];samples[N].append((a,b))
        for N,pairs in samples.items():
            pairs=sorted(pairs);pairs=pairs[::max(1,len(pairs)//16)];pairs+= [(a,1+b) for a in [.50,.65,.80] for b in [.50,.65,.80]]
            l=min(3,(N-2)//2);hy=Hybrid(N,l,K,'higher');stats=[];nref=0
            for a,b in pairs:
                try:W,g,H,x=exact(a,b,N,K)
                except ValueError:continue
                if min(np.diff(x))<=0:continue
                nref+=1
                try:w,v,h,u,res=hy.run(a,b)
                except ValueError:continue
                stats.append([abs(w-W),max(abs(v-g)),max(abs(h-H).flat),abs((h[0,1]-H[0,1])/H[0,1]),u,res])
            S=np.array(stats);print(m,N,l,len(stats),nref,*np.max(S,axis=0),flush=True)
