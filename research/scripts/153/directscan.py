from phase import *
from pathlib import Path

def main():
 a=np.load('/tmp/klin152/correction.npz');V=a['c'];v=a['dv'];sg=int(a['sign']);R=float(a['R']);n=int(np.sqrt(V.shape[1]/2))-1
 tr=[points(unpack(u,n,R),11,.75,.5) for u in V]
 def phases(e):
  p=unpack(V[0]+e*v[0],n,R);s=Step(p,3,sg,n,R);t=Step(s.out,3,-sg,n,R);return [p,s.out,t.out],s,t
 p,s,t=phases(0);data=[evalpts(a,b) for a,b in zip(p,tr)];g=np.concatenate([a for a,b in data]);u=s.matvec(v[0]);w=t.matvec(u);dg=np.concatenate([tangent(b,n,R,a) for (_,b),a in zip(data,(v[0],u,w))]);print('BASE',np.linalg.norm(g),np.linalg.norm(dg),flush=True)
 for e in map(float,sys.argv[1:]):
  vals=[]
  for sign in (1,-1):
   name=Path(f'direct_{e}_{sign}.npy')
   if e==.05: gg=np.load(f'/tmp/klin152/curv{sign}.npz')['f'][-len(g):]/300
   elif name.exists(): gg=np.load(name)
   else:
    pp,_,_=phases(sign*e);gg=np.concatenate([evalpts(a,b)[0] for a,b in zip(pp,tr)]);np.save(name,gg)
   vals.append(gg)
  gp,gm=vals;fd=(gp-gm)/(2*e);q=(gp+gm-2*g)/e**2
  print('SCAN',e,'FD',np.linalg.norm(fd-dg)/np.linalg.norm(dg),'Q',np.linalg.norm(q),'REMAINDER',np.linalg.norm(gp-g-e*dg),'CUBIC_CHECK',np.linalg.norm(gp-g-e*dg-e*e*q/2),flush=True)
  np.savez(f'directaudit_{e}.npz',g=g,dg=dg,q=q,fd=fd,gp=gp,gm=gm)
if __name__=='__main__':main()
