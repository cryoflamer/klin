from phase import *

def build(path,n):
 a=np.load(path);v=a['c'];v=v[0] if v.ndim==2 else v;n0=int(np.sqrt(v.size/2))-1;R=float(a['R']);sg=int(a['sign']);c=np.zeros((2,n+1,n+1));c[:,:n0+1,:n0+1]=v.reshape(2,n0+1,n0+1);return Cycle(unpack(c.ravel(),n,R),3,3,sg,n,R),sg
if __name__=='__main__':
 lens,ls=build(sys.argv[1],56);std,ss=build(sys.argv[2],64)
 print('SCALES',lens.area,std.area,flush=True)
 print('RESIDUES', [res(p[0]) for p in lens.pairs[:-1]],[res(p[0]) for p in std.pairs[:-1]],flush=True)
 # Match the unique positive residue, then preserve cyclic ordering.
 shift=(np.argmax([res(p[0]) for p in std.pairs[:-1]])-np.argmax([res(p[0]) for p in lens.pairs[:-1]]))%3
 x=np.linspace(-.9,.9,19)
 for i in range(3):
  j=(i+shift)%3;sg=ls*(-1)**i*ss*(-1)**j
  for k in range(2):
   a=np.array([lens.pairs[i][k].eval(u,v) for u in x for v in x]);b=np.array([std.pairs[j][k].eval(sg*u,sg*v) for u in x for v in x])*np.array([1,sg,sg,1,1,1]);d=np.max(abs(a-b),axis=0)
   print('PAIR',i,j,sg,k,'relative action',d[0]/max(abs(b[:,0])),'abs jets',d,flush=True)
