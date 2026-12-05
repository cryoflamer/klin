import numpy as np
import scipy
from scipy.optimize import root
from scipy.linalg import solve_banded
import mpmath as mp
import json
k=1.5

def f(z,l): return (1-l)*np.sin(z)+l*(z+z*z/2)
def df(z,l): return (1-l)*np.cos(z)+l*(1+z)
def periodic(q,l):
    return f((np.roll(q,1)+q)/2,l)+f((q+np.roll(q,-1))/2,l)-k*f(q,l)
def matrices(q,l):
    z=(q[:-1]+q[1:])/2; d=df(z,l); e=k*df(q[:-1],l)
    return np.array([np.array([[2*a/b-1,-2/b],[a,-1]]) for a,b in zip(e,d)])
def periodic_data(q,l):
    p=f((np.roll(q,1)+q)/2,l); mats=matrices(np.r_[q,q[0]],l)
    eig=[]
    for i in [0,4]:
        M=np.eye(2)
        for j in range(5):M=mats[(i+j)%5]@M
        val,v=np.linalg.eig(M); idx=np.argmax(abs(val)) if i==0 else np.argmin(abs(val)); eig.append((val[idx],v[:,idx]/v[0,idx]))
    return p,eig

def seed(N):
    mp.mp.dps=65; K=mp.mpf('1.5')
    def F(z):
        q,p=z;P=K*mp.sin(q)-p;return mp.matrix([2*mp.asin(P)-q,P])
    def G(z):
        for _ in range(5):z=F(z)
        return z
    s=mp.findroot(lambda q:F(F(mp.matrix([q,0])))[0],mp.mpf('-.5907496054'))
    z=mp.matrix([s,0]); q=[]
    for _ in range(5):q.append(float(z[0]));z=F(z)
    q=np.array(q); p,e=periodic_data(q,0)
    s=mp.matrix([s,0]); A=mp.matrix([[mp.diff(lambda x:G(mp.matrix([x,s[1]]))[i],s[0]),mp.diff(lambda x:G(mp.matrix([s[0],x]))[i],s[1])] for i in range(2)])
    lam=(mp.trace(A)+mp.sqrt(mp.trace(A)**2-4))/2 if hasattr(mp,'trace') else ((A[0,0]+A[1,1])+mp.sqrt((A[0,0]+A[1,1])**2-4))/2
    v=mp.matrix([A[0,1],lam-A[0,0]]);v=v/mp.norm(v);v=v if v[0]>0 else -v
    eps=mp.mpf('1e-7')/lam**(N//5-11)
    def trajectory(t):
        z=s+eps*t*v;out=[z]
        for _ in range(N):z=F(z);out.append(z)
        return out
    t=mp.findroot(lambda t:trajectory(t)[-1][0],(mp.mpf('4.16507'),mp.mpf('4.16508')))
    traj=trajectory(t);return q,np.array([float(z[0]) for z in traj]+[-float(z[0]) for z in traj[-2::-1]])

def solve_orbit(q,l):
    sol=root(lambda q:periodic(q,l),q,tol=1e-11)
    if np.max(abs(periodic(sol.x,l)))>1e-11:raise ValueError('periodic residual')
    if np.max(abs(sol.x-q))>0.1:raise ValueError('periodic jump')
    p,e=periodic_data(sol.x,l)
    if not all(np.isreal(x[0]) for x in e) or not (e[0][0]>1.001 and 0<e[1][0]<.999):raise ValueError('hyperbolicity')
    if np.min(df((np.roll(sol.x,1)+sol.x)/2,l))<=0:raise ValueError('periodic inverse')
    return sol.x,p,e

def resid(q,l,s,p,e):
    z=(q[:-1]+q[1:])/2; a=f(z,l); d=df(z,l)/2; b=k*f(q,l); E=k*df(q,l)
    R=np.r_[a[0]+p[0]+e[0][1][1]*(q[0]-s[0])-b[0],a[:-1]+a[1:]-b[1:-1],a[-1]-p[4]-e[1][1][1]*(q[-1]-s[4])]
    J=np.zeros((3,len(q)));J[0,1:]=d;J[2,:-1]=d;J[1,1:-1]=d[:-1]+d[1:]-E[1:-1];J[1,0]=d[0]+e[0][1][1]-E[0];J[1,-1]=d[-1]-e[1][1][1]
    return R,J

def solve_segment(q,l,s,p,e):
    for j in range(15):
        R,J=resid(q,l,s,p,e); err=max(abs(R))
        if err<3e-15:return q,err,j
        dx=solve_banded((1,1),J,-R)
        if np.max(abs(dx))>0.1:raise ValueError('segment correction > .1')
        for i in range(12):
            z=q+dx*2**(-i)
            if max(abs(resid(z,l,s,p,e)[0]))<err:break
        else: raise ValueError('segment line search')
        q=z
    raise ValueError('segment iterations')

def diagnostics(q,l,s,p,e,err,j):
    N=(len(q)-1)//2; z=(q[:-1]+q[1:])/2; P=f(z,l); mats=matrices(q,l)
    if max(abs(z))>=np.pi/2 or min(df(z,l))<1e-4:raise ValueError('inverse branch')
    p0=p[0]+e[0][1][1]*(q[0]-s[0]); pc=P[N-1]; end=P[-1]; startdist=np.hypot(q[0]-s[0],p0-p[0]); enddist=np.hypot(q[-1]-s[4],end-p[4]);
    if max(startdist,enddist)>1e-5 or min(startdist,enddist)<1e-13:raise ValueError('tail distance')
    u=e[0][1]/np.linalg.norm(e[0][1]);v=e[1][1]/np.linalg.norm(e[1][1]);
    for A in mats[:N]:u=A@u;u/=np.linalg.norm(u)
    for A in mats[N:][::-1]:v=np.linalg.solve(A,v);v/=np.linalg.norm(v)
    sinang=abs(np.linalg.det(np.array([u,v])))
    if sinang<1e-4:raise ValueError('small tangent angle')
    return dict(l=float(l),q=float(q[N]),p=float(pc),sinangle=float(sinang),angle_deg=float(np.degrees(np.arcsin(sinang))),multiplier=float(e[0][0]),mind=float(min(df(z,l))),minmid=float(min(z)),maxmid=float(max(z)),startdist=float(startdist),enddist=float(enddist),resid=float(err),newton=j)

def run(N):
    s,q=seed(N);s,p,e=solve_orbit(s,0);q,err,j=solve_segment(q,0,s,p,e);row=diagnostics(q,0,s,p,e,err,j);print(N,row,flush=True); rows=[row]; rejects=[]; last=0.;step=.001; path=[q.copy()];saddles=[s.copy()]
    while last<1 and len(rows)<301:
        l=min(1.,last+step)
        try:
            sn,pn,en=solve_orbit(s,l)
            # shift phase-specific tails along periodic continuation; taper to zero near middle
            pred=q.copy(); w=np.maximum(0,1-np.arange(N+1)/max(1,N-10));pred[:N+1]+=w*(sn-s)[np.arange(N+1)%5];pred[N:]+=w[::-1]*(sn-s)[(4+np.arange(-N,1))%5]
            qn,err,j=solve_segment(pred,l,sn,pn,en)
            row=diagnostics(qn,l,sn,pn,en,err,j)
            if abs(row['q']-rows[-1]['q'])>.06 or abs(row['p']-rows[-1]['p'])>.06:raise ValueError('intersection jump')
        except (ValueError,np.linalg.LinAlgError) as ex:
            rejects.append(dict(l=l,step=step,reason=str(ex)));step/=2
            if step<1e-6:break
            continue
        q,s, last=qn,sn,l; rows.append(row); path.append(q.copy());saddles.append(s.copy());step=min(.01,step*1.3)
        if len(rows)%10==0 or l==1:print(N,row,flush=True)
    print('STOP',N,rows[-1],rejects[-5:],flush=True)
    return dict(N=N,rows=rows,rejects=rejects,segments=[a.tolist() for a in path],saddles=[a.tolist() for a in saddles])
if __name__=='__main__':
    print(np.__version__,scipy.__version__,mp.__version__)
    import sys
    a=run(int(sys.argv[1]));json.dump(a,open(sys.argv[2],'w'),indent=1)
