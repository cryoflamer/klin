import sys
from pathlib import Path
sys.path[:0]=[str(Path(__file__).resolve().parent.parent/p) for p in ['131','129','126','125']]
from resolution import resize,Step,np

def read(path,q,N):
 a=np.full((2,N,N,6),np.nan);ctrl=[]
 for l in Path(path).read_text().splitlines():
  s=l.split()
  if s[0]!='ROW' or int(s[1])!=q:continue
  i,j=map(int,s[2:4]);v=np.array(list(map(float,s[4:]))).reshape(2,10);a[:,i,j]=v[:,:6];ctrl.extend(v[:,6:])
 assert np.isfinite(a).all();k=N//2;g=a[0];f=(g[:,k,0]-g[k,:,0])/2;fp=(g[:,k,1]-g[k,:,2])/2;fpp=(g[:,k,3]-g[k,:,5])/2
 a[:,:,:,0]-=f[:,None]-f[None,:];a[:,:,:,1]-=fp[:,None];a[:,:,:,2]+=fp[None,:];a[:,:,:,3]-=fpp[:,None];a[:,:,:,5]+=fpp[None,:];return a,np.array(ctrl)
if __name__=='__main__':
 p,sign=resize(sys.argv[1],56,.95);s=Step(p,sign,56)
 for q,N,path,ref in [(305,5,sys.argv[2],p),(1292,5,sys.argv[2],s.out),(5473,3,'surf5473.log',p),(23184,1,'center.log',s.out)]:
  a,ctrl=read(path,q,N);x=np.linspace(-.125,.125,N) if N>1 else np.array([0.]);b=np.array([[[f.eval(i,j) for j in x] for i in x] for f in ref]);d=abs(a-b);print(q,'max',d.max(axis=(1,2)),'controls',ctrl.min(axis=0),ctrl.max(axis=0),flush=True)
  if N>1:print('rel',d[:,:,:,0].max(axis=(1,2))/abs(b[:,:,:,0]).max(axis=(1,2)),flush=True)
  else:print('center lens',a[:,0,0],'reference',b[:,0,0],flush=True)
