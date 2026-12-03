import numpy as np
from cycle import Step, unpack, vec, sym
from phase import points, both, evalpts, tangent
from residual_jet import residual_jet

n=6;R=1.05;sg=1
ref=np.tile(((-1.)**(np.arange(n+1)[:,None]+np.arange(n+1))).ravel(),2)
def state(V):
    p=[unpack(v,n,R) for v in V];S=[Step(a,3,sg*(-1)**i,n,R) for i,a in enumerate(p)]
    A=Step(S[0].out,3,-sg,n,R);B=Step(A.out,3,sg,n,R);M=Step(S[1].out,3,sg,n,R)
    f=np.array([vec(S[2].out)*ref-V[0],vec(S[0].out)-V[1],vec(S[1].out)-V[2]])
    h=np.array([f[0],(vec(B.out)-vec(M.out))*ref,(vec(M.out)-vec(S[2].out))*ref]);d=vec(B.out)*ref-V[0]
    return p,S,A,B,M,f,h,d

def direct(z):return [z[0][0],z[1][0].out,z[2].out]
def paths(p,grids):return [evalpts(a,b)[1] for a,b in zip(p,grids)]
def values(p,grids):return np.concatenate([evalpts(a,b)[0] for a,b in zip(p,grids)])
def common(p,q,N,span,shift):
    out=[]
    for a,b in zip(p,q):
        good=[]
        for x,y in points(a,N,span,shift):
            try:both(b,x,y);good.append((x,y))
            except ValueError:pass
        assert good;out.append(good)
    return out

def main():
    c=np.zeros((2,n+1,n+1));c[:,1,1]=-R**2;c[:,2,0]=c[:,0,2]=.501*R**2/2
    c[1,1,0]=.2*R;c[1,0,1]=-.2*R;c[:,4,0]=c[:,0,4]=.0001
    p=unpack(c.ravel(),n,R);a=Step(p,3,1,n,R);b=Step(a.out,3,-1,n,R)
    V=np.array([vec(p),vec(a.out),vec(b.out)])
    rng=np.random.default_rng(157)
    def delta(scale):
        x=np.zeros((3,2,n+1,n+1));x[:,:,:4,:4]=rng.normal(size=(3,2,4,4))*scale
        return np.array([[sym(y) for y in row] for row in x]).reshape(V.shape)
    V=V+delta(1e-6);u=delta(1e-5);v=delta(2e-6)
    z=state(V);p=z[0];q=direct(z)
    tr=common(p,q,5,.3,.5);hr=common(p,q,6,.35,.23)
    print('counts',list(map(len,tr)),list(map(len,hr)))
    args=(paths(p,tr),paths(q,tr),paths(p,hr),paths(q,hr))
    j,k,cj,ck=residual_jet(z,u,*args,acceleration=v)
    def actual(W):
        zz=state(W);p=zz[0];q=direct(zz)
        return np.r_[zz[5].ravel(),zz[6].ravel(),zz[7],100*values(p,tr),300*values(q,tr)],np.r_[values(p,hr),values(q,hr)]
    def lin(W,d):
        zz=state(W);p,S,A,B,M=zz[:5];x,y,z=d
        a,b,c=[s.matvec(v) for s,v in zip(S,d)];c=c*ref;aa=A.matvec(a);bb=ref*B.matvec(aa);mm=ref*M.matvec(b)
        f=np.array([c-x,a-y,b-z]);h=np.array([f[0],bb-mm,mm-c]);dd=bb-x
        def stack(pp,grids,d):return np.concatenate([tangent(t,n,R,v) for t,v in zip(paths(pp,grids),d)])
        q=direct(zz);du=[x,a,aa]
        return np.r_[f.ravel(),h.ravel(),dd,100*stack(p,tr,d),300*stack(q,tr,du)],np.r_[stack(p,hr,d),stack(q,hr,du)]
    rel=lambda a,b:np.linalg.norm(a-b)/np.linalg.norm(b)
    jj,cc=lin(V,u);print('FIRST',rel(j,jj),rel(cj,cc));assert max(rel(j,jj),rel(cj,cc))<1e-8
    r0,c0=actual(V)
    for h in [.1,.05,.025,.0125]:
        plus=V+h*u+h*h*v/2;minus=V-h*u+h*h*v/2
        rp,cp=actual(plus);rm,cm=actual(minus)
        jp,gp=lin(plus,u+h*v);jm,gm=lin(minus,u-h*v)
        errors=[rel((rp-rm)/(2*h),j),rel((rp+rm-2*r0)/h**2,k),rel((cp+cm-2*c0)/h**2,ck),rel((jp-jm)/(2*h),k),rel((gp-gm)/(2*h),ck)]
        print('FD',h,*errors)
    assert max(errors[-2:])<1e-5
    print('PASS')
if __name__=='__main__':main()
