"""Decode accepted numerical checkpoint and calculate Borel-Pade diagnostics."""
import base64,zlib,hashlib,sys,math
from pathlib import Path
import mpmath as m
import numpy as np
m.mp.dps=100
root=Path(__file__).resolve().parents[1]
number=Path(__file__).stem.split('-')[0]
p=Path(sys.argv[1]) if len(sys.argv)>1 else root/f'checkpoints/{number}/graph-128-512.b64'
raw=zlib.decompress(base64.b64decode(p.read_bytes()))
assert len(raw)==8385
assert hashlib.sha256(raw).hexdigest()=='6c391de11e3d22320d17069577d40416384f50b2d1daf8d8b4b0e7760a00f2ab'
ints=[int.from_bytes(raw[j:j+65],'big',signed=True) for j in range(0,len(raw),65)]
n=len(ints)-1
g=[m.mpf(a)*m.power(2,-512)*m.power(8,j-1)*(1j if j%2 else 1) for j,a in enumerate(ints)]
h=[m.re(z*1j**j) for j,z in enumerate(g)]
print('actual low',[m.nstr(x,25) for x in g[:12]])
for j in [16,32,64,80,96,112,128]:
 print(j,m.nstr(abs(g[j])**(m.mpf(1)/j),12),m.nstr((abs(g[j])/m.gamma(1+m.mpf(j)/4))**(m.mpf(1)/j),12))
for r in range(4):
 b=[h[j]/m.gamma(1+m.mpf(j)/4) for j in range(r,n+1,4)]
 print('r',r)
 for d in (8,10,12,14,15):
  if 2*d>=len(b):continue
  num,den=m.pade(b,d,d)
  roots=np.roots([complex(a) for a in den[::-1]])
  zeros=np.roots([complex(a) for a in num[::-1]])
  def near(target):
   z=min(roots,key=lambda x:abs(x-target))
   return (complex(round(z.real,6),round(z.imag,6)),round(min(abs(z-q) for q in zeros),8))
  print(d,'near +pi,-pi',near(math.pi),near(-math.pi),'smallest modulus',sorted(round(abs(z),6) for z in roots)[:3])
