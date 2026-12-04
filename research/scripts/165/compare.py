import sys,json,hashlib
import numpy as np
from trial164 import model, metrics
from pathlib import Path
b,p,a=map(Path,sys.argv[1:4]); fac=float(sys.argv[4]);
with np.load(b,allow_pickle=False) as f: base=dict(f)
with np.load(p,allow_pickle=False) as f: prop=dict(f)
with np.load(a,allow_pickle=False) as f: acc=dict(f)
assert np.array_equal(acc['c'],base['V']+float(acc['fac'])*prop['dv']+float(acc['fac'])**2*prop['acc'])
grids=[[base[f'grid{i}_{j}'] for j in range(3)] for i in range(6)]
W=base['V']+fac*prop['dv']; print('INPUT',[hashlib.sha256(x.read_bytes()).hexdigest() for x in (b,p,a)],flush=True)
try:
 m=metrics(model(W,int(base['sign']),float(base['R'])),grids,float(prop['weight']))
except (ValueError,RuntimeError) as e:print('REJECT',fac,repr(e),flush=True);sys.exit(0)
ok=bool(np.all(m[:5]<base['base'][:5]) and np.all(m[5:9]<=base['base'][5:9]));print('LINEAR',fac,json.dumps(m.tolist()),'ACCEPT',ok,flush=True)
print('RATIO_LINEAR_QUADRATIC',json.dumps((m/acc['metrics']).tolist()),flush=True)
with open(f'linear-{fac}.npz','xb') as f:np.savez_compressed(f,c=W,metrics=m,fac=fac,sign=base['sign'],R=base['R'])
