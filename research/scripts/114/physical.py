import numpy as np
from scipy.optimize import brentq
from test import Model,Orbit,KS
import sys

def fun(m,K,mix,fine=False):
 model=Model(m,K);model.mix=mix;model.bs=model.fit.copy();p,q=m,m*m+1;P,Q=q,m*q+p
 orbs=[Orbit(m,a,b,j) for a,b in [(p,q),(P,Q)] for j in range(2)]
 for L in np.linspace(0,1,101 if fine else 41):v=[o.move(model,L) for o in orbs]
 R=[max(v[0][0],v[1][0]),max(v[2][0],v[3][0])];f=R[1]-R[0]
 print('PHYS',m,mix,K,*R,f,max(z[1] for z in v),flush=True);return f
if __name__=='__main__':
 fine='--fine' in sys.argv
 for m in map(int,[a for a in sys.argv[1:] if a!='--fine'] or [4]):
  for mix in ([1] if fine else [0,1]):
   try:
    K=KS[m-4];a,b=(K,K+.09) if mix==0 else ((K-.045,K-.01) if fine else (K-.06,K))
    r=brentq(lambda k:fun(m,k,mix,fine),a,b,xtol=1e-9);print('ROOT',m,mix,r,flush=True)
   except Exception as e:print('FAIL PHYS',m,mix,repr(e),flush=True)
