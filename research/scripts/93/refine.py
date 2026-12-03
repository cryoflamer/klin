import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'92'))
import curve as cv
from curve import *
cv.omega=(np.sqrt(13)-3)/2
for k in [1.4878,1.488,1.48815,1.48825,1.48835,1.48845,1.48855]:
 try:
  z=cv.curve(k,257,np.load('b%.8f.npy'%k));z=cv.curve(k,513,z);np.save('fine%.8f.npy'%k,z)
 except Exception as e:print('fail',k,e,flush=True)
