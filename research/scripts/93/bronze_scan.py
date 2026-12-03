import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'92'))
from scan import *
for k in np.arange(1.487,1.5001,.0005):
 try:z,J,C=parent(k)
 except:continue
 vals=[]
 for r in np.geomspace(.0002,.04,26):
  w,s=freq(z+np.linalg.solve(C,[r,0]),k,C,z,1024)
  if np.isfinite(w):vals.append((round(r,7),round(w,7),round(s,3)))
 print('k',round(k,7),'linear',np.arccos(np.trace(J)/2)/(2*np.pi),'vals',vals,flush=True)
