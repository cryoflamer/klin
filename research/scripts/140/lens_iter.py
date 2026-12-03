from cycle import *
m,n,R,q=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),int(sys.argv[4]);pairs,meta=load(sys.argv[5],n,R);p=pairs[q];sign=(-1)**meta[q][0];areas=[];old=p
for i in range(4):
 try:
  p,a=step(p,m,n,R,sign);areas.append(a);print('RESULT',i+1,res(p[0]),'cycle scale',np.prod(areas[-2:])**(-.5) if i%2 else None,flush=True);sign=-sign
 except Exception as e:print('FAIL',repr(e));break
np.savez(f'lens{m}_{n}.npz',c=vec(p),sign=sign,R=R)
