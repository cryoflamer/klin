import numpy as np
from scipy.interpolate import CubicSpline
from geometric import Cell, profile, KS,TW
from pathlib import Path
import sys

def read(f):
 return {(int(a[0]),float(a[2])):{a[i]:float(a[i+1]) for i in range(3,len(a),2)} for l in Path(f).read_text().splitlines()[1:] if (a:=l.split())}
rows=read(sys.argv[1]);N=64
for m,K in enumerate(KS,4):
 def residual(a):return rows[m,a]['amp1']-rows[m,a]['model_amp1']
 ds=2*np.array([.025,.05]);bs=np.linalg.solve(np.column_stack([ds**2,ds**4]),[residual(.025)/2,residual(.05)/2]);norm=abs(rows[m,0]['amp1']);pred=lambda a:2*(bs[0]*(2*a)**2+bs[1]*(2*a)**4)
 print('two',m,'b2',bs[0],'b4',bs[1],'holdout',[round(abs(pred(a)-residual(a))/norm,8) for a in [.1,.15,.2,.25]],flush=True)
 qs=np.arange(m-1,m+7);data=[profile(q,K,N) for q in [*qs,32]];V=CubicSpline(qs,np.log([x[0]-data[-1][0] for x in data[:-1]]));A=[CubicSpline(qs,np.log([abs(x[1][j]) for x in data[:-1]])) for j in range(2)];sign=np.sign(data[1][1][:2]);cell=Cell(m,K,3);cell.init();grid=np.arange(N)/N
 for a in [.05,.1,.15,.2]:
  u=np.array([-a,0,a]);d=m+np.roll(u,-1)-u;t=m*(np.arange(3)+.5)+u;mid=(t+np.r_[t[1:],t[0]+3*m])/2;w=[];md=[];co=[];errs=[];eigs=[];dxs=[]
  for c in grid:
   v=cell.root(c+u,K);w.append(v[0]);errs.append(v[3]);eigs.append(v[2]);dxs.append(v[4]);S=np.exp(V(d)).sum()+3*data[-1][0]
   for j in range(2):
    cs=np.cos(TW*(j+1)*(t+c));S+=.5*sign[j]*np.sum(np.exp(A[j](d))*(cs+np.roll(cs,-1)))
   md.append(S);co.append(S+np.sum((bs[0]*(d-m)**2+bs[1]*(d-m)**4)*np.cos(TW*(mid+c))))
  amp=lambda x:np.fft.rfft(np.array(x)-np.mean(x))[1].real*2/N
  real,orig,new=map(amp,[w,md,co]);print('three',m,a,real,orig,new,'err0',abs(real-orig)/(1.5*norm),'err1',abs(real-new)/(1.5*norm),'res',max(errs),'eig',min(eigs),'dx',min(dxs),flush=True)
