from loader import *
if __name__=='__main__':
 n=int(sys.argv[1]);a,sg=resize(sys.argv[2],n,.95);b,sg2=resize(sys.argv[3],n,.95)
 if sg!=sg2:
  signs=(-1.)**(np.arange(n+1)[:,None]+np.arange(n+1));a=[fromc(p.cs[0]*signs,.95) for p in a];sg=-sg
 s,t,evs,vs,pts=obs(a,sg,n);u,v=cycle(b,sg2,n)
 for k,p,q in [(0,a,b),(1,s.out,u.out)]:
  x=np.linspace(-.9,.9,19);aa=np.array([[[f.eval(i,j) for j in x] for i in x] for f in p]);bb=np.array([[[f.eval(i,j) for j in x] for i in x] for f in q]);d=abs(aa-bb);print('COMPARE',k,'abs',d.max(axis=(1,2)),'relative action',d[:,:,:,0].max(axis=(1,2))/abs(bb[:,:,:,0]).max(axis=(1,2)),flush=True)
