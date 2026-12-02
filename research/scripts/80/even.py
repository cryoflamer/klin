import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'79'))
import precision as p
import mpmath as mp
mp.mp.dps=42
k=mp.mpf('1.49746');p.k=k
def initial(x,kind):
 if kind==2:return mp.matrix([x,0]),mp.matrix([1,0])
 P=k*mp.sin(x)/2;u=k*mp.cos(x)/2
 return mp.matrix([P,x-mp.asin(P)]),mp.matrix([u,1-u/mp.sqrt(1-P*P)])
def shot(x,n,kind):
 z,v=initial(x,kind);w,J,_,_=p.iterate(z,n//2);v=J*v;P,Y=w
 if kind==2:return Y,v[1]
 t=mp.asin(P)+Y;d=k*mp.cos(t)/2
 return P-k*mp.sin(t)/2,(1-d/mp.sqrt(1-P*P))*v[0]-d*v[1]
def solve(x,n,kind):
 for j in range(30):
  g,d=shot(x,n,kind)
  if abs(g)<mp.mpf('1e-33'):break
  dx=g/d
  if abs(dx)>mp.mpf('.0001'):raise ValueError('step '+str(dx))
  x-=dx
 else:raise ValueError('iter')
 z,_=initial(x,kind);w,J,t,pts=p.iterate(z,n,True);S=mp.fsum(2*(1-mp.cos((a+b)/2))-k*(1-mp.cos(a)) for a,b in zip(t,t[1:]+t[:1]));return x,z,(2-J[0,0]-J[1,1])/4,S,mp.norm(w-z),pts
if __name__=='__main__':
 for n,wind in [(720,55),(3050,233)]:
  res=[]
  for kind in [2,1]:
   if kind==2:seed=mp.mpf('-.90457098588740816822697')
   else:
    _,_,_,pts=p.iterate(mp.matrix([mp.mpf('-.90457098588740816822697'),0]),1165,True)
    w=min(pts,key=lambda z:abs(z[0]-k*mp.sin(mp.asin(z[0])+z[1])/2));seed=mp.asin(w[0])+w[1]
   try:r=solve(seed,n,kind)
   except Exception as e:print('failed',n,kind,seed,e,flush=True);continue
   print(n,kind,'seed',mp.nstr(seed,20),'root',mp.nstr(r[0],25),'z',*[mp.nstr(x,25) for x in r[1]],'R',mp.nstr(r[2],18),'S',mp.nstr(r[3],32),'res',mp.nstr(r[4],5),'sep',mp.nstr(min(mp.norm(mp.matrix(v)-r[1]) for v in r[5][1:]),7),flush=True);res.append(r)
  if len(res)==2:print('gap',n,mp.nstr(abs(res[0][3]-res[1][3]),18),flush=True)
