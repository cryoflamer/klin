import numpy as np, json
from scipy.optimize import root
import bridge007 as b
from saddle009 import Hess

def run():
    a=json.load(open('/tmp/region009-55.json')); s=np.array(a['states'][-1]['s']); l=a['rows'][-1]['l']; k=a['rows'][-1]['k']; b.k=k; rows=[]
    for amp in [-.09,-.075,-.06,-.045,-.03,-.02,-.01,-.005,-.002,-.001]:
        def eq(x):return np.r_[b.periodic(x[:-1],x[-1]),x[0]-x[2]-amp]
        sol=root(eq,np.r_[s,l],tol=1e-11);q,ln=sol.x[:-1],sol.x[-1];err=max(abs(eq(sol.x)));assert err<1e-11 and max(abs(q-s))<.2
        M=np.eye(2)
        for J in b.matrices(np.r_[q,q[0]],ln):M=J@M
        tr=float(np.trace(M));r=dict(amp=amp,k=k,l=float(ln),trace=tr,mu=float((tr+np.sqrt(tr*tr-4))/2),resid=float(err),q=q.tolist());rows.append(r);print(r);s,l=q,ln
    json.dump(rows,open('/tmp/amplitude009.json','w'),indent=1)
if __name__=='__main__':run()
