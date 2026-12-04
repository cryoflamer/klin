import sys,json
import numpy as np
from cycle import Step,unpack,vec
from phase import evalpts,tangent
from trial164 import model,direct,metrics
from scipy.linalg import lstsq
from scipy.optimize import minimize,LinearConstraint
from pathlib import Path

a=np.load(sys.argv[1],allow_pickle=False);b=np.load(sys.argv[2],allow_pickle=False)
V=a['c'];sg=int(a['sign']);R=float(a['R']);n=int(np.sqrt(V.shape[1]/2))-1;ref=np.tile((-1.)**(np.arange(n+1)[:,None]+np.arange(n+1)),(2,1)).ravel();weight=100.;ridge=.1;kmax=40
grids=[[b[f'grid{i}_{j}'] for j in range(3)] for i in range(6)]
z=model(V,sg,R);p,S,A,B,M,f,h,d=z
vals=[];ps=[]
for i,grid in enumerate(grids):
 pairs=p if i%2==0 else direct(z)
 tmp=[evalpts(a,g) for a,g in zip(pairs,grid)];vals.append(np.concatenate([v for v,t in tmp]));ps.append([t for v,t in tmp])
g,gd,cg,cd,vg,vd=vals;base=np.r_[f.ravel(),h.ravel(),d,weight*g,3*weight*gd];cb=np.r_[cg,cd];caps=np.r_[np.full(len(cg),.85*np.max(abs(cg))),np.full(len(cd),.85*np.max(abs(cd)))];m=metrics(z,grids);np.testing.assert_allclose(m,a['metrics'],rtol=1e-10,atol=1e-12);print('BASE',json.dumps(m.tolist()),flush=True)
def linear(u):
 x,y,z=u.reshape(V.shape);a,b,c=[s.matvec(v) for s,v in zip(S,(x,y,z))];c=c*ref;aa=A.matvec(a);bb=ref*B.matvec(aa);mm=ref*M.matvec(b)
 ff=np.array([c-x,a-y,b-z]);hh=np.array([ff[0],bb-mm,mm-c]);dd=bb-x;du=(x,a,aa)
 def stack(i):return np.concatenate([tangent(t,n,R,v) for t,v in zip(ps[i],du if i%2 else (x,y,z))])
 return np.array([c,a,b]).ravel(),np.r_[ff.ravel(),hh.ravel(),dd,weight*stack(0),3*weight*stack(1)],np.r_[stack(2),stack(3)]
Q=[];J=[];K=[];u=f.ravel()/np.linalg.norm(f)
for i in range(kmax):
 Q.append(u);l,j,k=linear(u);J.append(j);K.append(k);q=np.array(Q)
 for _ in range(2):l-=q.T@(q@l)
 t=np.linalg.norm(l)
 if (i+1)%10==0:print('BASIS',i+1,flush=True)
 if t<1e-13:break
 u=l/t
Q,J,K=[np.array(a).T for a in (Q,J,K)];k=Q.shape[1];JJ=np.vstack([J,ridge*np.eye(k)]);_,sv,vt=np.linalg.svd(JJ,full_matrices=False);P=vt.T/sv;KP=K@P
rhs=-base;offset=cb;b0=lstsq(JJ,np.r_[rhs,np.zeros(k)],cond=1e-12)[0];y0=(vt@b0)*sv
scale=max(np.linalg.norm(y0),1e-8);Z=KP*scale/caps[:,None];c=offset/caps;y=y0/scale
sol=minimize(lambda x:.5*np.sum((x-y)**2),y,jac=lambda x:x-y,constraints=[LinearConstraint(Z,-1-c,1-c)],method='SLSQP',options={'ftol':1e-12,'maxiter':300});coeff=P@(sol.x*scale);violation=np.max(abs((offset+K@coeff)/caps));print('QP',sol.success,violation,flush=True);assert sol.success and violation<=1+1e-6
dv=(Q@coeff).reshape(V.shape)
with open('linearization.npz','xb') as f:np.savez_compressed(f,V=V,sign=sg,R=R,Q=Q,J=J,K=K,dv=dv,a=coeff,base=base,cb=cb,caps=caps,weight=weight,ridge=ridge,kmax=kmax,metrics=m,**{f'grid{i}_{j}':g for i,gg in enumerate(grids) for j,g in enumerate(gg)})
print('LINEAR_NORM',np.linalg.norm(dv),'PREDICTED',np.linalg.norm(base+J@coeff),flush=True)
