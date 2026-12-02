from asym import *
kap=.9149913135443741
mucoef=-12*np.sqrt(7/3)*np.sin(2*ag)
fold=9*kap**2/(32*b6)
for d in [.02,.01,.005]:
    ar,br,u,P,S,c,e=jet(d); Si=np.linalg.inv(S)
    def ev(w,mu):
        shift=mu*d*d/mucoef;a,b=ar+shift,br-shift;u,P,_,_=data(a,b);center=np.array([u,P]);z=center+S@(d*w);out,J=iterate(z,a,b,6)
        return Si@(out-z)/d**3,Si@(J-np.eye(2))@S/d**2, J,z,a,b
    theta=(np.arctan2(e,c)+np.pi)/3;unit=np.array([np.cos(theta),np.sin(theta)])
    for mu in [1.,1.6]:
        for rr in [(3*kap+np.sqrt(9*kap**2-32*b6*mu))/(8*b6),(3*kap-np.sqrt(9*kap**2-32*b6*mu))/(8*b6)]:
            sol=root(lambda w:ev(w,mu)[:2],rr*unit,jac=True,tol=1e-8);f,M,J,z,a,b=ev(sol.x,mu)
            print('detune',d,mu,'pred r/d',rr,'r/d',np.linalg.norm(sol.x),'scaled det',np.linalg.det(M),'res',np.linalg.norm(f),'physical',physical(z,a,b))
    def ff(v):
        f,M,*_=ev(v[:2],v[2]);return np.r_[f,np.linalg.det(M)]
    sol=root(ff,np.r_[3*kap/(8*b6)*unit,fold],options={'eps':1e-6},tol=1e-7)
    print('fold',d,'mu/d^2',sol.x[2],'pred',fold,'res',np.linalg.norm(ff(sol.x)), 'r/d',np.linalg.norm(sol.x[:2]),'success',sol.success)
