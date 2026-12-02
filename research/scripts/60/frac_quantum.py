from fractional_basis import *
import test
from broad import run
# Preserve earlier polynomial fit, if present. This is an output file, not a source.
from pathlib import Path
import shutil
if Path('fractional.npz').exists() and not Path('fractional_poly.npz').exists():
    shutil.copyfile('fractional.npz','fractional_poly.npz')
test.pot=fpot
for kind in ['sym','asym']:
    d=np.load(f'frac_{kind}_12.npz');np.savez('fractional.npz',l=d['l'],r=d['r'])
    print('fractional profile',kind,flush=True)
    run('fractional',8)
    data=np.load('fractional_broad8.npz');np.savez(f'frac_{kind}_broad8.npz',**{k:data[k] for k in data.files})
