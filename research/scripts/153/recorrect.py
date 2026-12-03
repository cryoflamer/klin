import numpy as np
from scipy.linalg import lstsq
from scipy.optimize import minimize, LinearConstraint
b=np.load('/tmp/klin152/basis.npz');c=np.load('/tmp/klin152/correction.npz');z=np.load('audit_0.05.npz');p=np.load('curv_0.5_1.npz');m=np.load('curv_0.5_-1.npz');p0=np.load('/tmp/klin152/curv1.npz');m0=np.load('/tmp/klin152/curv-1.npz')
V=c['c'];v=c['dv'];assert np.array_equal(b['V'],V) and all(np.array_equal(x['V'],V) and np.array_equal(x['dv'],v) for x in [p,m,p0,m0]);Q=b['Q'];K=b['K'];a=Q.T@v.ravel();assert np.linalg.norm(Q@a-v.ravel())<1e-12
J=np.vstack([-b['F'],-b['H'],-b['D'],100*b['G'],300*b['DG']]);q=(p['f']+m['f']-2*z['basevec'])/.25;cb=(p0['g']+m0['g']-.05**2*z['cq'])/2;cq=(p['g']+m['g']-2*cb)/.25
k=Q.shape[1];ridge=float(b['ridge']);JJ=np.vstack([J,ridge*np.eye(k)]);_,sv,vt=np.linalg.svd(JJ,full_matrices=False);P=vt.T/sv;caps=np.repeat([.85*max(abs(x)) for x in np.split(cb,2)],len(cb)//2);off=cb+K@a+.5*cq
b0=lstsq(JJ,np.r_[-.5*q,np.zeros(k)],cond=1e-12)[0];y0=(vt@b0)*sv;scale=max(np.linalg.norm(y0),1e-8);y=y0/scale;Z=(K@P)*scale/caps[:,None];cc=off/caps
sol=minimize(lambda x:.5*np.sum((x-y)**2),y,jac=lambda x:x-y,constraints=[LinearConstraint(Z,-1-cc,1-cc)],method='SLSQP',options={'ftol':1e-12,'maxiter':300});beta=P@(sol.x*scale);acc=(Q@beta).reshape(V.shape);cap=np.max(abs((off+K@beta)/caps));print('QP',sol.success,cap,'ACC',np.linalg.norm(acc),'REMAIN',np.linalg.norm(.5*q+J@beta),flush=True);assert sol.success and cap<=1+1e-6
np.savez('correction5.npz',dv=v,acc=acc,c=V,sign=c['sign'],R=c['R'])
