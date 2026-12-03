import numpy as np
from scipy.interpolate import CubicSpline
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'113'))
from geometric import Cell,profile,KS,TW
BS=[(-.00105537703749,.00182445242465),(.000337169346556,-.000611760456209),(-.000103618247256,.000175256530046),(.0000389903448692,-.0000673129439527),(-.0000146508450224,.0000241740061574),(.00000613479528409,-.0000102688271729),(-.00000260641475014,.00000423234178840)]
train=[[-a,0,a] for a in [.07,.11,.15]]+[[ -.13,-.03,.16],[-.16,.03,.13]]
test3=[[-.2,0,.2],[-.08,-.06,.14],[-.18,.02,.16],[-.12,.04,.08]]
test4=[[-.15,-.05,.05,.15],[-.2,.03,.07,.1],[-.16,.13,-.06,.09],[-.15,.15,-.15,.15],[-.2,-.1,.12,.18]]
def run(m,N):
 K=KS[m-4];qs=np.arange(m-1,m+7);data=[profile(q,K,N) for q in [*qs,32]];A=[CubicSpline(qs,np.log([abs(x[1][j]) for x in data[:-1]])) for j in range(2)];sg=np.sign(data[1][1][:2]); b2,b4=BS[m-4];norm=abs(data[1][1][0]); cells={b:Cell(m,K,b) for b in [3,4]};[v.init() for v in cells.values()];grid=np.arange(N)/N
 def sample(u):
  u=np.array(u);b=len(u);cell=cells[b];t=m*(np.arange(b)+.5)+u;d=m+np.roll(u,-1)-u;z=d-m;mid=t+d/2;w=[];err=[];eig=[];dx=[];con=[]
  for c in grid:
   r=cell.root(c+u,K);w.append(r[0]);err.append(r[3]);eig.append(r[2]);dx.append(r[4]);con.append(r[5])
  W=np.fft.rfft(np.array(w)-np.mean(w))[1]*2/N
  old=np.sum(.5*sg[0]*np.exp(A[0](d))*(np.exp(1j*TW*t)+np.exp(1j*TW*(t+d)))+(b2*z*z+b4*z**4)*np.exp(1j*TW*mid));f=np.sum(z**3*np.exp(1j*TW*mid));f5=np.sum(z**5*np.exp(1j*TW*mid))
  return W,old,f,f5,max(err),min(eig),min(dx),max(con),b*norm
 tr=[sample(u) for u in train]; y=np.array([(r[0]-r[1])/r[-1] for r in tr]); X=np.array([[r[2]/r[-1],r[3]/r[-1]] for r in tr]); xx=np.vstack([X.real,X.imag]);yy=np.r_[y.real,y.imag];b3=np.linalg.lstsq(xx[:,:1],yy,rcond=None)[0][0];bs=np.linalg.lstsq(xx,yy,rcond=None)[0];print('FIT',m,N,b3,*bs,'cond',np.linalg.cond(xx),flush=True)
 for typ,us,rs in [('train',train,tr),('test3',test3,[sample(u) for u in test3]),('test4',test4,[sample(u) for u in test4])]:
  for i,(u,r) in enumerate(zip(us,rs)):
   W,old,f,f5,er,eig,dx,con,normb=r;errs=[abs(W-old)/normb,abs(W-old-b3*f)/normb,abs(W-old-bs[0]*f-bs[1]*f5)/normb];print('ROW',m,N,typ,i,*errs,er,eig,dx,con,'coef',W.real,W.imag,old.real,old.imag,f.real,f.imag,flush=True)
if __name__=='__main__':
 for m in map(int,sys.argv[2:] or range(4,11)):run(m,int(sys.argv[1]))
