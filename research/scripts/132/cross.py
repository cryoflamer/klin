from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
import numpy as np
from pathlib import Path
pairs=[('p72_1_1.4876252528767477.log','p305_2_-.8883166742170782.log'),('p305_2_-.8883166742170782.log','p1292retry.log')]
for a,b in pairs:
 x=np.loadtxt(a);y=np.loadtxt(b);f=CubicSpline(x[:,2],x[:,4]);g=CubicSpline(y[:,2],y[:,4]);lo=max(x[0,2],y[0,2]);hi=min(x[-1,2],y[-1,2]);k=brentq(lambda k:f(k)-g(k),lo,hi,xtol=1e-15);print('cross',format(k,'.15f'),f(k),g(k),g(k,1)/f(k,1));print('seeds',CubicSpline(x[:,2],x[:,3])(k),CubicSpline(y[:,2],y[:,3])(k))
