import numpy as np
from scipy.optimize import brentq, root
s=np.sqrt(3)/2
ag=np.arccos((1-np.sqrt(7))/2)/2
b6=.1403489895801544

def pars(a): return 1/np.tan(a),1/np.tan(2*a),1/(8*np.sin(a)**3*np.cos(a))
def data(alpha,beta):
    A,B,C=pars(alpha); D,E,F=pars(beta)
    u=np.sqrt((A-D)/(4*C+B-4*F-E)); P=(4*C+B)*u*u-A
    Js=[]; Hs=[]
    for j,(a,w) in enumerate([(alpha,u),(beta,-u)]):
        _,B,C=pars(a); sign=2*j-1
        l=np.array([-2*B*w,1.]); D=sign/(4*C*u); v=np.array([1.,0.])+D*l
        V=-D*B*np.diag([1.,0.])-sign/(64*C*C*u**3)*np.outer(l,l)
        J=np.array([v,np.array([0.,1.])+2*B*(-w*v-w*np.array([1.,0.]))])
        W=B*(-2*w*V+np.outer(v,v)-np.diag([1.,0.]))
        Js.append(J); Hs.append(np.array([V,W]))
    J1,J2=Js; H1,H2=Hs
    J=J2@J1; H=np.einsum('ij,jkl->ikl',J2,H1)+np.einsum('iab,aj,bk->ijk',H2,J1,J1)
    return u,P,J,H

def geom(delta,detune=0):
    def fun(a): return np.trace(data(a+delta,np.pi-a+delta)[2])+1
    a=brentq(fun,ag-.06,ag+.06,xtol=1e-15)+detune
    return a+delta,np.pi-a+delta

def jet(delta):
    alpha,beta=geom(delta);u,P,J,H=data(alpha,beta); l=np.sqrt(J[0,1]/s); m=(-.5-J[0,0])/(s*l); S=np.array([[l,0],[m,1/l]])
    R=np.linalg.solve(S,J@S); V=np.einsum('ij,jab,ak,bl->ikl',np.linalg.inv(S),H,S,S)
    W=sum(np.einsum('ij,jab,ak,bl->ikl',np.linalg.matrix_power(R,2-j),V,np.linalg.matrix_power(R,j),np.linalg.matrix_power(R,j)) for j in range(3))
    a=-W[1,0,0]/3; b=W[0,0,0]/3
    pred=np.array([[[3*b,-3*a],[-3*a,-3*b]],[[-3*a,-3*b],[-3*b,3*a]]])
    assert np.max(abs(W-pred))<1e-11, (W,pred)
    assert np.max(abs(R@R@R-np.eye(2)))<1e-12
    return alpha,beta,u,P,S,a,b

def kick(z,a,j):
    A,B,C=pars(a);u,P=z;b=P+A-B*u*u;sgn=2*j-1
    v=u+sgn*np.sqrt(b/C);w=b-A+B*v*v
    D=sgn/(2*C*np.sqrt(b/C));dv=np.array([1.,0.])+D*np.array([-2*B*u,1.]); dw=np.array([-2*B*u,1.])+2*B*v*dv
    return np.array([v,w]),np.array([dv,dw])
def iterate(z,a,b,steps):
    J=np.eye(2)
    for j in range(steps):
        z,M=kick(z,[a,b][j%2],j%2);J=M@J
    return z,J

def physical(z,a,b):
    u,P=z;A,B,C=pars(b);old=u-np.sqrt((P+A-B*u*u)/C)
    wout=(old-np.cos(2*b)*u)/np.sin(2*b)
    pos=np.array([-P-u*wout,1-(u*u+wout*wout)/2]); vel=np.array([u,wout]); maxerr=0.; minflight=np.inf
    for j in range(6):
        hits=[]
        for k,ang in enumerate([a,b]):
            e=np.array([np.cos(ang),np.sin(ang)]);n=np.array([-e[1],e[0]])*(1-2*k)
            for tt in np.roots([-n[1]/2,n@vel,n@pos]):
                if abs(tt.imag)>1e-10 or tt.real<1e-8:continue
                t=tt.real;r=pos+vel*t+np.array([0.,-t*t/2]);v=vel+np.array([0.,-t])
                if r@e>0 and v@n<0:hits.append((t,k,r,v-2*(v@n)*n))
        t,k,pos,vel=min(hits,key=lambda h:h[0]);assert k==j%2
        z,_=kick(z,[a,b][j%2],j%2);err=np.max(abs(z-np.array([vel[0],-pos[0]-vel[0]*vel[1]])));maxerr=max(maxerr,err);minflight=min(minflight,t)
    return maxerr,minflight

def islands(d):
    a,b,u,P,S,c,e=jet(d);center=np.array([u,P]);Si=np.linalg.inv(S);k=np.hypot(c,e);r=3*k/(4*b6);th=(np.arctan2(e,c)+np.pi)/3
    def fun(w):
        z=center+S@(d*w);out,J=iterate(z,a,b,6);return Si@(out-z)/d**3,Si@(J-np.eye(2))@S/d**2
    results=[]
    for j in range(3):
        theta=th+2*j*np.pi/3; w0=r/d*np.array([np.cos(theta),np.sin(theta)]); sol=root(fun,w0,jac=True,tol=1e-9);w=sol.x;z=center+S@(d*w);out,J=iterate(z,a,b,6);evals=np.linalg.eigvals(J);assert max(abs(out-z))<2e-14;assert min(abs(evals.imag))>0
        nxt,_=iterate(z,a,b,2);results.append((z,w,evals,nxt,physical(z,a,b)))
    err=max(min(np.linalg.norm(v[3]-w[0]) for w in results) for v in results)
    print('island',d,'rpred/d',r/d,'r/d',[np.linalg.norm(v[1]) for v in results],'angle/d2',[abs(np.angle(v[2][0]))/d**2 for v in results],'cycle err',err,'trace check',max(v[4][0] for v in results),'minflight',min(v[4][1] for v in results))

if __name__=='__main__':
    print('base',np.rad2deg(ag))
    for d in [0,1e-5,-1e-5,1e-4,1e-3,-1e-3,.005,.01,-.01,.02]:
        A,B,u,P,S,a,b=jet(d)
        print(d,np.rad2deg([A,B]), (A+B-np.pi)/2, (A-ag-d)/(d*d) if d else 0,a,b,np.hypot(a,b)/(abs(d) or 1))
    for d in [.02,.01,.005,.002,.001]:islands(d)
