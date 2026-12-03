from lens import *
if __name__=='__main__':
 n=int(sys.argv[1]);seed=sys.argv[2];pair,sign=resize(seed,n,.95)
 for j in range(int(sys.argv[3])):
  s=Step(pair,sign,n);print('ADVANCE',j+1,s.area,res(s.out[0]),s.ext,s.err,flush=True);pair=s.out;sign=-sign;np.savez(f'advance{n}_{j+1}.npz',c=vec(pair),sign=sign)
 obs(pair,sign,n)
