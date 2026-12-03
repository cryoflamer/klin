import pathlib,sys
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parent.parent/'94'))
from standard import *
refs={4:.8047254471606572,5:.7210161462463118,6:.6473563208790142,7:.5847911807961981,8:.5321529038736203,9:.4877946141408,10:.45017307648071576}
for m in map(int,sys.argv[1:]):
 K=refs[m];pq=[(p,q) for p,q in conv(m,15) if m*m+1<=q<=105000];pq=pq[-2:];f=open(f'seed{m}.txt','w');print(m,repr(K),len(pq),file=f)
 for p,q in pq:
  u=[None,None];prev=0.
  while prev<K:
   step=min(.005,K-prev)
   while True:
    kk=min(K,prev+step)
    try:v=[solve(p,q,j,kk,u[j]) for j in range(2)];break
    except ValueError:
     step*=.5
     if step<1e-10:raise
   prev=kk;u=v
  print(p,q,file=f)
  for v in u:print(len(v),*v,file=f)
  print(m,q,flush=True)
 f.close()
