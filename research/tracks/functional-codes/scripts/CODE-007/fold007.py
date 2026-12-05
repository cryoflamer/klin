import bridge007 as b
import numpy as np
from scipy.optimize import root,brentq
import json,sys

def run(N,filename):
    a=json.load(open(filename)); q=np.array(a['segments'][-1]); s=np.array(a['saddles'][-1]); l=a['rows'][-1]['l']; init=np.r_[q,l]; rows=[]
    def evaluate(x):
        def eq(v):
            sn,p,e=b.solve_orbit(s,v[-1]);R,_=b.resid(v[:-1],v[-1],sn,p,e);return np.r_[R,v[N]-x]
        sol=root(eq,init,tol=1e-10);v=sol.x;err=np.max(abs(eq(v)))
        assert err<1e-12 and np.max(abs(v[:-1]-q))<.06
        sn,p,e=b.solve_orbit(s,v[-1]);m=b.matrices(v[:-1],v[-1]);u=e[0][1];w=e[1][1]
        for A in m[:N]:u=A@u;u/=np.linalg.norm(u)
        for A in m[N:][::-1]:w=np.linalg.solve(A,w);w/=np.linalg.norm(w)
        D=np.linalg.det(np.array([u,w]));pC=b.f((v[N-1]+v[N])/2,v[-1]);z=(v[:-2]+v[1:-1])/2
        row=dict(q=float(x),l=float(v[-1]),p=float(pC),det=float(D),resid=float(err),mind=float(min(b.df(z,v[-1]))));rows.append(row);return D,row,v,sn
    for x in [-.00480,-.00475,-.00470,-.00465,-.00460,-.00455,-.00450]:evaluate(x)
    print(N,'scan',rows,flush=True)
    a0=rows[0]['q'];b0=rows[-1]['q'];assert rows[0]['det']*rows[-1]['det']<0
    x=brentq(lambda x:evaluate(x)[0],a0,b0,xtol=2e-13)
    D,row,v,sn=evaluate(x);print(N,'fold',row,flush=True)
    return dict(N=N,rows=rows,fold=row,segment=v[:-1].tolist(),saddle=sn.tolist())
if __name__=='__main__':
    a=run(int(sys.argv[1]),sys.argv[2]);json.dump(a,open(sys.argv[3],'w'),indent=1)
