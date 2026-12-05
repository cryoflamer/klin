import comp008 as c
import bridge007 as b
import numpy as np
from scipy.optimize import root
import json,sys
N=int(sys.argv[1]);a=json.load(open(f'/tmp/comp008-{N}.json'));q=np.array(a['segments'][-1]);s=np.array(a['saddles'][-1]);l=a['rows'][-1]['l'];target=a['target'];rows=[]
for k in [1.7518,1.752,1.7521,1.7522,1.7523,1.7525,1.753,1.754,1.756,1.76]:
 def eq(x):
  R,D,*_=c.setup(x[:-1],x[-1],k,s,N);return np.r_[R,D-target]
 sol=root(eq,np.r_[q,l],tol=1e-10);qn,ln=sol.x[:-1],float(sol.x[-1]);R,D,sn,p,e=c.setup(qn,ln,k,s,N);err=max(abs(eq(sol.x)))
 if err>1e-9 or max(abs(qn-q))>.08:raise ValueError('branch jump')
 z=(qn[:-1]+qn[1:])/2;row=dict(k=k,l=ln,q=float(qn[N]),p=float(b.f(z[N-1],ln)),det=float(D),mu=float(e[0][0]),mind=float(min(b.df(z,ln))),err=float(err),tail0=float(abs(qn[0]-sn[0])*np.linalg.norm(e[0][1])),tail1=float(abs(qn[-1]-sn[4])*np.linalg.norm(e[1][1])));rows.append(row);print(row,flush=True);q,l,s=qn,ln,sn
json.dump(rows,open(f'/tmp/fold008-{N}.json','w'),indent=1)
