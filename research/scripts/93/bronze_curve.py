import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'92'))
import curve as cv
from curve import *
cv.omega=(np.sqrt(13)-3)/2
k=1.4875;cen,J,C=parent(k);Ci=np.linalg.inv(C);r=brentq(lambda r:freq(cen+Ci@[r,0],k,C,cen,8192)[0]+cv.omega,.011,.014);print('radius',r,flush=True)
t=np.arange(129)/129;Z=cen+np.stack([np.cos(2*np.pi*t),np.sin(2*np.pi*t)],1)*r@Ci.T
z=cen+Ci@[r,0];pts=[]
for i in range(4096):pts.append(z);z,_=it(z,k,5)
pts=np.array(pts);th=(-cv.omega*np.arange(len(pts)))%1;m=np.arange(-32,33);coef=np.linalg.lstsq(np.exp(2j*np.pi*np.outer(th,m)),pts,rcond=None)[0];Z=(np.exp(2j*np.pi*np.outer(np.arange(65)/65,m))@coef).real
Z=cv.curve(k,65,Z);Z=cv.curve(k,129,Z);np.save('b%.8f.npy'%k,Z)
for k in np.arange(1.48755,1.49051,.00005):
 try:Z=cv.curve(k,129,Z);np.save('b%.8f.npy'%k,Z)
 except Exception as e:print('fail',k,e,flush=True);break
