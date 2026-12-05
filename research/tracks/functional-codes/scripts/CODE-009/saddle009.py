import json, numpy as np, sys
from scipy.optimize import root
import bridge007 as b

def Hess(q,l,k):
    d=b.df((q+np.roll(q,-1))/2,l)/2
    H=np.diag(d+np.roll(d,1)-k*b.df(q,l))
    for j in range(5):H[j,(j+1)%5]=H[(j+1)%5,j]=d[j]
    return H

def run():
    a=json.load(open('/tmp/region009-55.json')); s=np.array(a['states'][-1]['s']); l=a['rows'][-1]['l']; k=a['rows'][-1]['k'];print('initial Hess eig',np.linalg.eigvalsh(Hess(s,l,k)))
    def eq(x,k):
        b.k=k; q,l=x[:-1],x[-1]; eig=np.linalg.eigvalsh(Hess(q,l,k));return np.r_[b.periodic(q,l),eig[np.argmin(abs(eig))]]
    rows=[]
    for k in [1.749,1.751,1.753,1.755,1.757,1.759,1.761]:
        sol=root(lambda x:eq(x,k),np.r_[s,l],tol=1e-11); q,ln=sol.x[:-1],sol.x[-1]; err=max(abs(eq(sol.x,k))); assert err<1e-10 and max(abs(q-s))<.5
        p=b.f((np.roll(q,1)+q)/2,ln); M=np.eye(2)
        for A in b.matrices(np.r_[q,q[0]],ln):M=A@M
        row=dict(k=k,l=float(ln),trace=float(np.trace(M)),resid=float(err),q=q.tolist());rows.append(row); print(row,flush=True)
    json.dump(rows,open('/tmp/saddle009.json','w'),indent=1)
if __name__=='__main__':run()
