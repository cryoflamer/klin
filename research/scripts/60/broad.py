from test import *
from scipy.optimize import linear_sum_assignment

def run(name,M):
 d=np.load(name+'.npz');l,r=d['l'],d['r'];N=256;levels=112;scale=112.;cc=np.zeros(M);ref=None
 train=np.arange(96)[np.arange(96)%3!=2];hold=np.arange(96)[np.arange(96)%3==2]
 # Freeze a branch reference by gradual switching on the classical kicks.
 for t in np.linspace(0,1,25)[1:]:
  e,V,ev,o,J,U=calc(name,t*l,t*r,cc,N,levels,ref,scale);ref=V
  if t==1:print(name,'tracked base',bands(e),max(abs(e[96:])),min(o),flush=True)
 base=ref.copy();e,V,ev,o,J,U=calc(name,l,r,cc,N,levels,base,scale)
 def stats(e):return [max(abs(e[train])),max(abs(e[hold])),max(abs(e[96:]))]
 print(name,M,'base',stats(e),flush=True)
 for it in range(6):
  e,V,ev,o,J,U=calc(name,l,r,cc,N,levels,ref,scale)
  if max(abs(e[train]))<1e-13:break
  step=np.linalg.lstsq(J[train],-e[train],rcond=1e-10)[0]
  for ls in range(10):
   test=cc+step*2.**(-ls);ee,*_=calc(name,l,r,test,N,levels,V,scale)
   if np.linalg.norm(ee[train])<np.linalg.norm(e[train]):cc=test;ref=V;break
  else:break
 e,V,ev,o,J,U=calc(name,l,r,cc,N,levels,ref,scale);print(name,M,'fit',stats(e),'norm',np.linalg.norm(cc),'overlap',min(o),'cond',np.linalg.cond(J[train]),flush=True)
 for N2 in [384,512]:
  vv=np.pad(V,((0,N2-N),(0,0)));ee,V2,ev2,o2,J2,U2=calc(name,l,r,cc,N2,levels,vv,scale);rr=np.linalg.norm(U2@vv-vv*ev,axis=0);print(name,M,N2,stats(ee),'overlap',min(o2),'res',max(rr),flush=True)
 np.savez(name+'_broad'+str(M)+'.npz',cc=cc,l=l,r=r)
if __name__=='__main__':
 import sys
 for name in sys.argv[1:]:run(name,8)
