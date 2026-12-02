"""Recompute the classical H20 coefficients of a compensated fit.
Run on the JSON-lines output of verify_quantum_constrained.py --order 20 --scale .1.
The ideal high-precision coefficients, not the double-precision rounded spline, are checked.
"""
import sys,json
from math import comb
import mpmath as mp
from verify_shifted_lens_higher import calc
mp.mp.dps=85
s=mp.sqrt(14133);k=mp.mpf(3)/8;T=mp.mpf('0.44');L=8
base=[mp.mpf(1)/4,mp.mpf(433)/2112-s/352,mp.mpf(0),mp.mpf(51611122823987)/13601090764800-mp.mpf(407566309)/11334242304*s,-mp.mpf(49609706924178611464372967003)/2506401455170820179230720000+mp.mpf(162923214437005605504386431)/954819601969836258754560000*s,mp.mpf(0),mp.mpf(0),mp.mpf(0),mp.mpf(0)]
target=[mp.mpf(2),-mp.mpf(25)/6,mp.mpf(1729)/80,-mp.mpf(1875)/14,mp.mpf(27816877)/36864]
H0=calc(19,base,num=mp.mpf)[10,10];b1=base.copy();b1[5]=1;S12=calc(19,b1,num=mp.mpf)[10,10]-H0;b2=base.copy();b2[6]=1;S14=calc(19,b2,num=mp.mpf)[10,10]-H0
zstar=(target[4]*k**9-H0)/S12
print('slopes',mp.nstr(S12,50),mp.nstr(S14,50),'base12',mp.nstr(zstar,50),flush=True)
for line in open(sys.argv[1]):
 if not line.startswith('{'):continue
 r=json.loads(line)
 if r.get('order')!=20 or 'z' not in r:continue
 z=[mp.mpf(str(x)) for x in r['z']];h=base.copy();h[5]=zstar
 for j in range(L):
  a=j+2;b=L-1-j;rm=mp.mpf(a)/(a+b);norm=rm**a*(1-rm)**b
  for i in range(b+1):
   n=6*(a+i)
   if n<=18:h[n//2-1]+=z[j]*comb(b,i)*(-1)**i/norm/T**n
 da12=h[5]-zstar;h[6]=-S12/S14*da12
 H=calc(19,h,num=mp.mpf)
 errs=[abs(H[2*m,2*m]/k**(2*m-1)-target[m-1]) for m in range(1,6)]
 print(r['N'],r['kind'],'maxerr',mp.nstr(max(errs),8),'a12',mp.nstr(h[5],12),'a14',mp.nstr(h[6],12),flush=True)
