from resolution import *

def read(path,log):
 data={}
 for line in Path(path).read_text().splitlines():
  a=line.split()
  if a[0]!='ROW':continue
  if log:q,i,j=map(int,a[1:4]);v=np.array(list(map(float,a[4:]))).reshape(2,8)
  else:q,i,j=map(int,a[3:6]);v=np.array(list(map(float,a[7:]))).reshape(2,10)
  data.setdefault(q,np.full((2,9,9,6),np.nan))[:,i,j,:]=v[:,:6]
 for a in data.values():
  assert np.isfinite(a).all();k=4;g=a[0];f=(g[:,k,0]-g[k,:,0])/2;fp=(g[:,k,1]-g[k,:,2])/2;fpp=(g[:,k,3]-g[k,:,5])/2
  a[:,:,:,0]-=f[:,None]-f[None,:];a[:,:,:,1]-=fp[:,None];a[:,:,:,2]+=fp[None,:];a[:,:,:,3]-=fpp[:,None];a[:,:,:,5]+=fpp[None,:]
 return data
if __name__=='__main__':
 a=read('standard.log',False);b=read('logpair.log',True);p,sign=resize(sys.argv[1],56,.95);s=Step(p,sign,56);x=np.linspace(-.75,.75,9)
 for q in sorted(a):
  ref=p if q in (17,305) else s.out
  c=np.array([[[f.eval(i,j) for j in x] for i in x] for f in ref]);d=abs(a[q]-b[q]);print('Q',q,'log vs standard max',d.max(axis=(1,2)), 'relative value',d[:,:,:,0].max(axis=(1,2))/abs(a[q][:,:,:,0]).max(axis=(1,2)))
  for name,v in [('standard',a[q]),('log',b[q])]:print(name,'cycle candidate',abs(v-c).max(axis=(1,2)))
