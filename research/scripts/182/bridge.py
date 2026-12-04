import numpy as np
from scipy.optimize import brentq,root
from math import sin,cos,tan,sqrt,pi
import json

def parameters(a,b):
    angles=np.array([a,b]); A=1/np.tan(angles); B=1/np.tan(2*angles); C=1/(8*np.sin(angles)**3*np.cos(angles))
    u=sqrt((A[0]-A[1])/(4*C[0]+B[0]-4*C[1]-B[1])); P=(4*C[0]+B[0])*u*u-A[0]
    return angles,B,C,u,P

def slopes(B,C,u):return -2*B*np.array([u,-u]),np.array([-1,1])/(4*C*u)
def mat(g,h):return np.array([[1+h*g,h],[2*g+h*g*g,1+h*g]])
def trace(g,h):return np.trace(mat(g[1],h[1])@mat(g[0],h[0]))
a=np.deg2rad(40); b=brentq(lambda b:trace(*slopes(*parameters(a,b)[1:4]))+1,np.deg2rad(65),np.deg2rad(80),xtol=1e-15)
angles,B,C,u,P=parameters(a,b); gw,hw=slopes(B,C,u); D=sqrt(3)/2; gc=np.array([-D/2,-D/2]); hc=np.array([-2.,2.]); centers=np.array([[-D/2,0],[D/2,0]])

def comp(s):
    g=(1-s)*gw+s*gc; h=(1-s)*hw+s*hc; A=h.prod(); H=h.sum(); G=g.sum()
    T=(-H+sqrt(H*H-3*A))/A
    return T/G

def G(i,x,s,k):
    q=[u,-u][i];return k*((1-s)*(-B[i]*(2*q*x+x*x))+s*gc[i]*sin(x))
def H(i,z,s):
    b0=4*C[i]*u*u; sign=[-1,1][i]
    # compute square-root difference without cancellation
    if s<1:
        if b0+z<=0:raise ValueError('wedge inverse')
        w=sign*z/(C[i]*(sqrt((b0+z)/C[i])+2*u))
    else:w=0.
    if s>0:
        if abs(z)>=1:raise ValueError('circle inverse')
        c=hc[i]*np.arcsin(z)
    else:c=0.
    return (1-s)*w+s*c

def step(z,i,s,k):
    x,y=z; t=y+G(i,x,s,k); X=x+H(i,t,s);return np.array([X,t-G(i,-X,s,k)])
def F(z,s,k):return step(step(z,0,s,k),1,s,k)

def wedge_start(z):
    q,p=z+np.array([u,P]);e=np.array([cos(angles[1]),sin(angles[1])]);n=np.array([e[1],-e[0]])
    r0=np.array([-p,1-q*q/2]);v0=np.array([q,0]);acc=np.array([0,-1.])
    valid=[]
    for t in np.roots([n@acc/2,n@v0,n@r0]):
        r=r0+v0*t+acc*t*t/2;v=v0+acc*t
        if r@e>0 and v@n>0:valid.append((r,v))
    assert len(valid)==1;return valid[0]
def wedge_trace(r,v):
    out=[]
    for i,a in enumerate(angles):
        e=np.array([cos(a),sin(a)]);n=np.array([-e[1],e[0]])*[1,-1][i]
        for t in np.roots([-n[1]/2,n@v,n@r]):
            if abs(t.imag)>1e-10 or t.real<=1e-8:continue
            t=t.real;rr=r+v*t+np.array([0,-t*t/2]);vv=v+np.array([0,-t])
            if rr@e>0 and vv@n<0:out.append((t,i,rr,vv-2*(vv@n)*n))
    return min(out,key=lambda x:x[0])
def wz(r,v,i):return np.array([v[0]-[-u,u][i],-r[0]-v[0]*v[1]-P])
def circle_start(z):
    x,y=z;theta=pi+x;v=np.array([cos(theta),sin(theta)]);n=np.array([-v[1],v[0]]);p=-y;p2=p-n@centers[1]
    return centers[1]+p2*n+sqrt(1-p2*p2)*v,v

def circle_trace(r,v):
    out=[]
    for i,c in enumerate(centers):
        w=r-c
        for t in np.roots([1,2*w@v,w@w-1]):
            if abs(t.imag)>1e-10 or t.real<=1e-8:continue
            t=t.real;rr=r+v*t;normal=rr-c
            if i==0 and (np.linalg.norm(rr-centers[1])<1 or v@normal<=0):continue
            if i==1 and (np.linalg.norm(rr-centers[0])>1 or v@normal>=0):continue
            out.append((t,i,rr,v-2*(v@normal)*normal))
    return min(out,key=lambda x:x[0])
def cz(r,v,i):
    theta=np.arctan2(v[1],v[0]);ref=[0,pi][i];x=(theta-ref+pi)%(2*pi)-pi;n=np.array([-v[1],v[0]]);return np.array([x,-n@r])

def main():
    rows=[];err=0.; det=0.; uncomp=[]; minmargin=1e9
    for s in np.linspace(0,1,101):
        k=comp(s);g=(1-s)*gw+s*gc;h=(1-s)*hw+s*hc;J=mat(k*g[1],h[1])@mat(k*g[0],h[0]);r=trace(g,h);uncomp.append(r);err=max(err,abs(np.trace(J)+1));det=max(det,abs(np.linalg.det(J)-1));rows.append([float(s),float(k),float(r),float(np.trace(J))])
    audits={};samples=np.array([[x,y] for x in np.linspace(-.005,.005,11) for y in np.linspace(-.005,.005,11)])
    for s,start,ray,coord in [(0,wedge_start,wedge_trace,wz),(1,circle_start,circle_trace,cz)]:
        e=0.;m=1e9;count=0
        for z0 in samples:
            z=z0.copy();r,v=start(z)
            for i in [0,1]:
                t,j,r,v=ray(r,v);assert j==i,(s,z0,j,i);z=step(z,i,s,comp(s));e=max(e,np.max(abs(z-coord(r,v,i))));m=min(m,t);count+=1
        audits[str(s)]={'hits':count,'maxerr':float(e),'min_flight':float(m)}
    # independent finite-difference Jacobian test on each sampled interpolation point
    fd=0.
    for s,k,_,_ in rows:
        g=(1-s)*gw+s*gc;h=(1-s)*hw+s*hc;J=mat(k*g[1],h[1])@mat(k*g[0],h[0]);d=1e-6;eye=np.eye(2);Jfd=np.column_stack([(F(d*v,s,k)-F(-d*v,s,k))/(2*d) for v in eye]);fd=max(fd,np.max(abs(J-Jfd)))
    out={'alpha_deg':40,'beta_deg':float(np.rad2deg(b)),'u':u,'P':P,'gw':gw.tolist(),'hw':hw.tolist(),'gc':gc.tolist(),'hc':hc.tolist(),'max_trace_error':err,'max_det_error':det,'max_fd_error':fd,'min_uncompensated_trace':min(uncomp),'min_comp':min(r[1] for r in rows),'audits':audits,'rows':rows}
    print(json.dumps({k:v for k,v in out.items() if k!='rows'},indent=2));open('results.json','w').write(json.dumps(out,indent=2)+'\n');print('numpy',np.__version__)
if __name__=='__main__':main()
