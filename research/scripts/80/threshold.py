from mpcritical import *
from scipy.optimize import brentq
cases=[(275,-.904557576576971564975935,'1.49745','1.49746',-.866),(445,-.907821549775111849834977,'1.49746','1.49747',-1.576),(1165,-.904570985887408168226970,'1.49746','1.49747',-.879),(1885,-.907825289052049255086501,'1.49746','1.49747',-1.589)]
for n,x,a,b,s in cases:
 def fun(k):
  kk=mp.mpf(str(k));x0=mp.mpf(str(x))+mp.mpf(str(s))*(kk-mp.mpf(a));return float(solve(x0,kk,n)[1]-mp.mpf('.25'))
 root=brentq(fun,float(a),float(b),xtol=1e-14);print(n,format(root,'.15f'),fun(root),flush=True)
