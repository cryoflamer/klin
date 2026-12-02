import mpmath as mp
mp.mp.dps=60
k=mp.mpf('1.497')
seeds=[(25,2,['.74688939','-.64389185'],['.74506825','-.63436414']),(40,3,['.74697417','-.66343457'],['.74780458','-.63185475']),(65,5,['.74885467','-.64260007'],['.74821493','-.63825962']),(105,8,['.74911762','-.64213116'],['.747649','-.63267098']),(170,13,['.749027','-.64229947'],['.74925278','-.64385874']),(275,21,['.74891265','-.65493621'],['.74944822','-.64499204']),(445,34,['.74523755','-.66239158'],['.74951944','-.64601616']),(240,1,['.7467141','-.66349633'],['.74738335','-.66254769'])]
def iterate(z,n,keep=False):
 p,y=z; a,b,c,d=map(mp.mpf,[1,0,0,1]); qs=[]; points=[]
 for j in range(n):
  x=mp.asin(p); t=x+y; u=k*mp.sin(t)-p; X=mp.asin(u); v=k*mp.cos(t); r=1/mp.sqrt(1-p*p); s=1/mp.sqrt(1-u*u); aa=v*r-1; bb=v; cc=s*aa-r; dd=s*bb-1
  a,b,c,d=aa*a+bb*c,aa*b+bb*d,cc*a+dd*c,cc*b+dd*d
  if keep:qs.append(t);points.append((p,y))
  p,y=u,X-t
 return mp.matrix([p,y]),mp.matrix([[a,b],[c,d]]),qs,points
def solve(seed,n):
 z=mp.matrix(list(map(mp.mpf,seed)))
 for j in range(25):
  w,J,_,_=iterate(z,n);r=w-z
  if mp.norm(r)<mp.mpf('1e-49'):break
  z-=mp.lu_solve(J-mp.eye(2),r)
 else:raise RuntimeError('Newton failed')
 w,J,qs,pts=iterate(z,n,True);assert mp.norm(w-z)<mp.mpf('1e-49')
 S=mp.fsum(2*(1-mp.cos((a+b)/2))-k*(1-mp.cos(a)) for a,b in zip(qs,qs[1:]+qs[:1])); tr=J[0,0]+J[1,1];sep=min(mp.norm(mp.matrix(p)-z) for p in pts[1:]);return z,tr,S,mp.norm(w-z),sep
if __name__=='__main__':
 for n,p,a,b in seeds:
  e=solve(a,n);h=solve(b,n);print(n,p,'tr',mp.nstr(e[1],20),mp.nstr(h[1],20),'R',mp.nstr((2-e[1])/4,12),mp.nstr((2-h[1])/4,12),'dS',mp.nstr(e[2]-h[2],18),'res',mp.nstr(max(e[3],h[3]),5),'sep',mp.nstr(min(e[4],h[4]),7),flush=True)
  print('seeds',[mp.nstr(i,35) for i in e[0]],[mp.nstr(i,35) for i in h[0]],flush=True)
 print(mp.__version__)
