from refine import *
if __name__=='__main__':
 n=int(sys.argv[1]);pair=load(sys.argv[2],48,.95,True);pair=[fromc(a.cs[0,:n+1,:n+1],.95) for a in pair];sign=1
 for j in range(4):
  s=Step(pair,sign,n);print('WARM',j+1,s.area,s.ext,s.err,flush=True);pair=s.out;sign=-sign
 np.savez(f'warm{n}.npz',c=vec(pair),sign=sign);refine(pair,sign,n,5)
