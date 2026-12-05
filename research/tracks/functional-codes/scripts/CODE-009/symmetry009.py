import numpy as np, json
from scipy.optimize import root
import bridge007 as b
from saddle009 import Hess
A=np.array([[1,0],[0,0],[-1,0],[0,1],[0,-1]])/np.sqrt(2)
S=np.array([[1,0,0],[0,1,0],[1,0,0],[0,0,1],[0,0,1]])
def eq(x,k):
    b.k=k; q=S@x[:3]; l=x[3]; H=Hess(q,l,k); return np.r_[b.periodic(q,l)[[0,1,3]],np.linalg.det(A.T@H@A)]
def run():
    old=json.load(open('/tmp/saddle009.json')); rows=[]
    for k in [1.749,1.751,1.752,1.7523,1.7525,1.753,1.755,1.757,1.759,1.761]:
        a=min(old,key=lambda x:abs(x['k']-k));q=np.array(a['q']);x0=np.r_[q[[0,1,3]],a['l']];sol=root(lambda x:eq(x,k),x0,tol=1e-12);x=sol.x;err=max(abs(eq(x,k)));assert err<1e-11
        q=S@x[:3];l=x[3];H=Hess(q,l,k); M=np.eye(2)
        for J in b.matrices(np.r_[q,q[0]],l):M=J@M
        row=dict(k=k,l=float(l),trace=float(np.trace(M)),antisym_eig=np.linalg.eigvalsh(A.T@H@A).tolist(),sym_eig=np.linalg.eigvalsh((S/np.sqrt(np.sum(S*S,axis=0))).T@H@(S/np.sqrt(np.sum(S*S,axis=0)))).tolist(),resid=float(err),q=q.tolist());rows.append(row);print(row)
    json.dump(rows,open('/tmp/symmetry009.json','w'),indent=1)
if __name__=='__main__':run()
