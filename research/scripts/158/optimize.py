"""One constrained analytic-curvature correction; fixed grids, legacy acceptance."""
import numpy as np
from scipy.optimize import minimize, LinearConstraint
from scipy.linalg import lstsq
from cycle import Step, unpack, vec
from phase import points, both, evalpts, tangent
from residual_jet import residual_jet


def model(V, sign, R):
    n=int(np.sqrt(V.shape[1]/2))-1
    ref=np.tile((-1.)**(np.arange(n+1)[:,None]+np.arange(n+1)),(2,1)).ravel()
    p=[unpack(v,n,R) for v in V]; S=[Step(a,3,sign*(-1)**i,n,R) for i,a in enumerate(p)]
    A=Step(S[0].out,3,-sign,n,R); B=Step(A.out,3,sign,n,R); M=Step(S[1].out,3,sign,n,R)
    f=np.array([vec(S[2].out)*ref-V[0],vec(S[0].out)-V[1],vec(S[1].out)-V[2]])
    h=np.array([f[0],(vec(B.out)-vec(M.out))*ref,(vec(M.out)-vec(S[2].out))*ref]); d=vec(B.out)*ref-V[0]
    return p,S,A,B,M,f,h,d


def direct(z):return [z[0][0],z[1][0].out,z[2].out]

def select(z):
    p=z[0]; q=direct(z)
    def feasible(grids):
        out=[]
        for pair,grid in zip(q,grids):
            good=[]
            for x,y in grid:
                try:both(pair,x,y);good.append((x,y))
                except ValueError:pass
            out.append(good)
        return out
    tr=[points(a,11,.75,.5) for a in p]; hr=[points(a,13,.78,.23) for a in p]; vr=[points(a,12,.77,.61) for a in p]
    return tr,feasible(tr),hr,feasible(hr),vr,feasible(vr)


def data(z,grids):
    result=[]; paths=[]
    for i,grid in enumerate(grids):
        pairs=z[0] if i%2==0 else direct(z)
        vals=[evalpts(a,b) for a,b in zip(pairs,grid)]
        result.append(np.concatenate([a for a,b in vals]));paths.append([b for a,b in vals])
    return result,paths


def propose(V, z, grids, weight=100., kmax=80, ridge=.03):
    (g,gd,cg,cd,vg,vd),ps=data(z,grids); p,S,A,B,M,f,h,d=z
    n=S[0].n;R=S[0].R;ref=np.tile((-1.)**(np.arange(n+1)[:,None]+np.arange(n+1)),(2,1)).ravel()
    base=np.r_[f.ravel(),h.ravel(),d,weight*g,3*weight*gd];cb=np.r_[cg,cd]
    caps=np.r_[np.full(len(cg),.85*np.max(abs(cg))),np.full(len(cd),.85*np.max(abs(cd)))]
    if np.any(caps<=0):raise ValueError('zero guard cap')
    def linear(u):
        x,y,z=u.reshape(V.shape);a,b,c=[s.matvec(v) for s,v in zip(S,(x,y,z))];c=c*ref;aa=A.matvec(a);bb=ref*B.matvec(aa);mm=ref*M.matvec(b)
        ff=np.array([c-x,a-y,b-z]);hh=np.array([ff[0],bb-mm,mm-c]);dd=bb-x
        du=(x,a,aa)
        def stack(i):return np.concatenate([tangent(t,n,R,v) for t,v in zip(ps[i],du if i%2 else (x,y,z))])
        return np.array([c,a,b]).ravel(),np.r_[ff.ravel(),hh.ravel(),dd,weight*stack(0),3*weight*stack(1)],np.r_[stack(2),stack(3)]
    Q=[];J=[];K=[];u=f.ravel()/np.linalg.norm(f)
    for _ in range(kmax):
        Q.append(u);l,j,k=linear(u);J.append(j);K.append(k);q=np.array(Q)
        for _ in range(2):l-=q.T@(q@l)
        t=np.linalg.norm(l)
        if t<1e-13:break
        u=l/t
    Q,J,K=[np.array(a).T for a in (Q,J,K)];k=Q.shape[1]
    JJ=np.vstack([J,ridge*np.eye(k)]);_,sv,vt=np.linalg.svd(JJ,full_matrices=False);P=vt.T/sv;KP=K@P
    def constrained(rhs,offset):
        b0=lstsq(JJ,np.r_[rhs,np.zeros(k)],cond=1e-12)[0];y0=(vt@b0)*sv
        scale=max(np.linalg.norm(y0),1e-8);Z=KP*scale/caps[:,None];c=offset/caps;y=y0/scale
        sol=minimize(lambda x:.5*np.sum((x-y)**2),y,jac=lambda x:x-y,constraints=[LinearConstraint(Z,-1-c,1-c)],method='SLSQP',options={'ftol':1e-12,'maxiter':300})
        coeff=P@(sol.x*scale);violation=np.max(abs((offset+K@coeff)/caps));print('QP',sol.success,violation,flush=True)
        if not sol.success or violation>1+1e-6:raise RuntimeError('QP infeasible')
        return coeff
    a=constrained(-base,cb);dv=(Q@a).reshape(V.shape)
    j,q,cj,cq=residual_jet(z,dv,*ps[:4],weight,3*weight)
    e1=np.linalg.norm(j-J@a)/max(np.linalg.norm(J@a),1e-30);e2=np.linalg.norm(cj-K@a)/max(np.linalg.norm(K@a),1e-30)
    print('JET',e1,e2,'curvature',np.linalg.norm(q),np.linalg.norm(cq),flush=True)
    if max(e1,e2)>1e-6:raise RuntimeError('jet disagrees with projected first derivative')
    ac=constrained(-.5*q,cb+K@a+.5*cq);acc=(Q@ac).reshape(V.shape)
    return dict(dv=dv,acc=acc,Q=Q,J=J,K=K,q=q,cq=cq,base=base,cb=cb,caps=caps,a=a,ac=ac)


def metrics(z,grids,weight=100.):
    (g,gd,cg,cd,vg,vd),_=data(z,grids);f,h,d=z[5:]
    return np.array([np.linalg.norm(np.r_[f.ravel(),h.ravel(),d,weight*g,3*weight*gd]),np.linalg.norm(gd),np.linalg.norm(f),np.linalg.norm(h),np.linalg.norm(d),*[np.max(abs(x)) for x in (cg,cd,vg,vd)],np.linalg.norm(g)])


def accepted(new,base):
    return np.all(new[:5]<base[:5]) and np.all(new[5:9]<=base[5:9])


def trial(V,sign,R,grids,correction,weight=100.):
    base=metrics(model(V,sign,R),grids,weight);print('BASE',base,flush=True)
    for fac in (1,.5,.25,.125,.0625,.03125):
        W=V+fac*correction['dv']+fac**2*correction['acc']
        try:new=metrics(model(W,sign,R),grids,weight)
        except (ValueError,RuntimeError) as ex:print('REJECT',fac,str(ex),flush=True);continue
        print('TRY',fac,new,flush=True)
        if accepted(new,base):return W,fac,base,new
    return None,0,base,None
