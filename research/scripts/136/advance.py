from loader import *
if __name__=='__main__':
 n=int(sys.argv[1]);p=read(n,.95,sys.argv[2:]);np.savez(f'wedge{n}.npz',c=vec(p),sign=1);sg=1
 for j in range(3):
  s=Step(p,sg,n);print('ADVANCE',j+1,s.area,s.ext,s.err,res(s.out[0]),flush=True);p=s.out;sg=-sg;np.savez(f'advance{n}_{j+1}.npz',c=vec(p),sign=sg)
