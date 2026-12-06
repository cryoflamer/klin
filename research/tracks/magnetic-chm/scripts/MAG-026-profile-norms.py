"""Compute normalized profile and correction norms from exact MAG-021 slope logs.
Usage: python MAG-026-profile-norms.py slopes.log
Only independent half-profile coefficients are summed.
"""
from fractions import Fraction as F
from math import comb
from pathlib import Path
import re,sys
for line in Path(sys.argv[1]).read_text().splitlines():
 if not line.startswith('m '):continue
 m=int(line.split()[1]);D=m+4;C=D//2
 g=list(reversed([F(int(a),int(b)) for a,b in re.findall(r'MPQ\((-?\d+),\s*(\d+)\)',line)]))
 assert len(g)==(C-4)//2 and g[0]
 p=[];d=F(0)
 for j,z in enumerate(g,1):
  d-=z;i=C-2*j
  beta=F((i-2)*(D-i-2)*comb(D,i),(C-2)**2*comb(D,C))
  p.append(beta*d/(F(-2,9)*4*j*g[0]))
 print(m,'l1 slopes',float(sum(map(abs,g))/abs(g[0])),'l1 P',float(sum(map(abs,p))),'max P',float(max(map(abs,p))),'near P',float(p[0]))
