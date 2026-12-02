import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'79'))
from probe import *
def check(p,k,n):
 parent,J=solve(np.array([.74769411,-.64774621]),k,5,1);C=chart(J);o=orbit(np.array([p,0.]),k,n,1);ix=np.argmin(np.linalg.norm(o[:5]-parent,axis=1));vv=(o[ix::5]-parent)@C.T;th=np.arctan2(vv[:,1],vv[:,0]);w=sum(np.angle(np.exp(1j*(np.roll(th,-1)-th))))/(2*np.pi);return w,min(np.linalg.norm(o[1:]-o[0],axis=1))
if __name__=='__main__':
 for line in Path(sys.argv[1]).read_text().splitlines():
  if line.startswith('stop'):continue
  a=line.split();n=int(a[0]);k=float(a[1]);ps=list(map(float,a[-2:]));print(n,k,*(check(p,k,n) for p in ps))
