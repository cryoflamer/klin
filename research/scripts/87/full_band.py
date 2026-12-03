import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'83'))
from local import DATA,barrier,np,G,shapely
from shapely.affinity import translate
from shapely import contains_xy,prepare

def run(m,N,T,seed,side):
 ds=[]; outs=[];ins=[];fs=[]
 for args in [DATA[1],DATA[0]]:
  k,d,e,c,*_=barrier(*args,m=m);d=translate(d,xoff=c[0]+.9,yoff=c[1]);e=translate(e,xoff=c[0]+.9,yoff=c[1]);ds.append(d);outs.append(e.difference(d));ins.append(d.difference(e));fs.append((e.difference(d).area+d.difference(e).area)/2)
 inner,outer=ds; raw=outs[0] if side==0 else ins[1]; lob=max(raw.geoms,key=lambda x:x.area) if raw.geom_type!="Polygon" else raw;print('entry within shell fraction',lob.intersection(outer).area/lob.area,flush=True)
 prepare(inner);prepare(outer);prepare(lob)
 rng=np.random.default_rng(seed);x0,y0,x1,y1=lob.bounds;pts=[];n=0
 while n<N:
  z=rng.uniform([x0,y0],[x1,y1],(10000,2));z=z[contains_xy(lob,z[:,0],z[:,1])];pts.append(z);n+=len(z)
 z=np.concatenate(pts)[:N];assert np.all(contains_xy(outer,z[:,0],z[:,1])) and not np.any(contains_xy(inner,z[:,0],z[:,1]));z[:,0]-=.9
 S=outer.area-inner.area; pi,po=np.array(fs)/S; print('uniform markov',pi,po,'mean',1/(pi+po),'eventual outer',po/(pi+po),flush=True)
 counts=np.zeros(3,int); counts[2]=N; active=np.ones(N,bool)
 time=np.zeros(N,int)
 for t in range(1,T+1):
  ix=np.flatnonzero(active);w=G(z[ix],k);assert np.isfinite(w).all();z[ix]=w;back=contains_xy(inner,w[:,0]+.9,w[:,1]);forward=~contains_xy(outer,w[:,0]+.9,w[:,1]);assert not np.any(back&forward);counts[0]+=sum(back);counts[1]+=sum(forward);active[ix[back|forward]]=False;time[ix]=t;counts[2]=sum(active)
  if t in [1,5,10,20,50,100,200,500,1000,2000,T]:
   sur=(1-pi-po)**t;print('t',t,'actual',counts/N,'markov',[(1-sur)*pi/(pi+po),(1-sur)*po/(pi+po),sur],flush=True)
  if not np.any(active):break
 print('side',side,'truncated dwell mean',time.mean(),'mean se',time.std(ddof=1)/np.sqrt(N),'cross flux lower estimate',lob.area*counts[1-side]/N,'cross flux remaining allowance',lob.area*counts[2]/N,'entry area',lob.area,flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
