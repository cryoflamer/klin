import json,sys
import numpy as np
import comp008 as c,bridge007 as b
N=int(sys.argv[1]);a=json.load(open(f'/tmp/comp008-{N}.json'));q=np.array(a['segments'][-1]);s=np.array(a['saddles'][-1]);k=1.7522;b.k=k
for l in [.24266,.2427,.243,.244,.245,.246,.25]:
 try:
  sn,p,e=b.solve_orbit(s,l);qn,err,j=b.solve_segment(q,l,sn,p,e);R,D,*_=c.setup(qn,l,k,s,N);mid=(qn[:-1]+qn[1:])/2;zz=np.r_[mid,(sn+np.roll(sn,-1))/2];lo=min(0.,min(zz));hi=max(0.,max(zz));aa=np.arcsin(l/(1-l));crit=[lo,hi]+[x for m in range(-2,3) for x in [aa+2*np.pi*m,np.pi-aa+2*np.pi*m] if lo<x<hi];margin=min(b.df(np.array(crit),l));assert margin>1e-3
  print(l,D,np.degrees(np.arcsin(abs(D))),margin,np.max(abs(qn-q)),err);q,s=qn,sn
 except (ValueError,np.linalg.LinAlgError,AssertionError) as ex:print('stop',l,ex);break
