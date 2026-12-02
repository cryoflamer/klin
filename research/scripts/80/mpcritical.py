import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'79'))
import precision as p
import mpmath as mp
mp.mp.dps=42

def shot(x,k,n):
 p.k=k;w,J,_,_=p.iterate(mp.matrix([x,0]),(n-1)//2);P,Y=w;t=mp.asin(P)+Y;v=k*mp.cos(t)/2
 return P-k*mp.sin(t)/2,(1-v/mp.sqrt(1-P*P))*J[0,0]-v*J[1,0]
def solve(x,k,n):
 for j in range(25):
  g,d=shot(x,k,n)
  if abs(g)<mp.mpf('1e-33'):break
  dx=g/d
  if abs(dx)>mp.mpf('.00002'):raise ValueError('step')
  x-=dx
 else:raise ValueError('iterations')
 w,J,qs,pts=p.iterate(mp.matrix([x,0]),n,True);err=mp.norm(w-mp.matrix([x,0]));R=(2-J[0,0]-J[1,1])/4;S=mp.fsum(2*(1-mp.cos((a+b)/2))-k*(1-mp.cos(a)) for a,b in zip(qs,qs[1:]+qs[:1]));return x,R,S,err
if __name__=='__main__':
 cases=[(275,'-.9045144091325806','-.9077360713691597'),(445,'-.9077262209195733','-.9045198244058511'),(1165,'-.9045186684599031','-.9077289040121127'),(1885,'-.9077285','-.9045189')]
 for n,a,b in cases:
  xs=list(map(mp.mpf,[a,b]));old=mp.mpf('1.4974');last=[mp.mpf('-.85') if x>mp.mpf('-.905') else mp.mpf('-1.6') for x in xs]
  for ks in ['1.4974','1.497425','1.49745','1.49746','1.49747','1.49748','1.49749','1.4975']:
   k=mp.mpf(ks);dk=k-old
   try:r=[solve(x+v*dk,k,n) for x,v in zip(xs,last)]
   except Exception as e:print('stop',n,ks,str(e),flush=True);break
   print(n,ks,*[mp.nstr(v[1],15) for v in r],'gap',mp.nstr(r[0][2]-r[1][2],15),'err',mp.nstr(max(v[3] for v in r),5),'p',*[mp.nstr(v[0],24) for v in r],flush=True)
   if dk:last=[(v[0]-x)/dk for v,x in zip(r,xs)]
   xs=[v[0] for v in r];old=k
