import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'83'))
from local import DATA,barrier,np,G,shapely
from shapely.affinity import translate
from shapely import contains_xy,prepare,constrained_delaunay_triangles
from itertools import combinations

def sample(lobe,N,rng):
    polys=[lobe] if lobe.geom_type=='Polygon' else list(lobe.geoms)
    tris=[]
    for p in polys:
        if p.area>0 and p.geom_type=='Polygon':
            tris.extend(np.asarray(t.exterior.coords)[:3] for t in constrained_delaunay_triangles(p).geoms if t.area>0)
    tri=np.array(tris); a=tri[:,1]-tri[:,0]; b=tri[:,2]-tri[:,0]; w=abs(a[:,0]*b[:,1]-a[:,1]*b[:,0])/2
    assert abs(w.sum()/lobe.area-1)<1e-7
    idx=rng.choice(len(w),N,p=w/w.sum()); u=rng.random((N,2)); u[u.sum(axis=1)>1]=1-u[u.sum(axis=1)>1]; return tri[idx,0]+a[idx]*u[:,0,None]+b[idx]*u[:,1,None]

def run(m,N,T,seed):
    ds=[]
    for args in DATA:
        k,d,e,c,*_=barrier(*args,m=m); d=translate(d,xoff=c[0]+.9,yoff=c[1]); e=translate(e,xoff=c[0]+.9,yoff=c[1]); ds.append((d.area,args[0],d,e))
    ds.sort(key=lambda x:x[0]); rng=np.random.default_rng(seed)
    for _,_,d,e in ds:prepare(d);prepare(e)
    for (ai,ni,di,ei),(ao,no,do,eo) in combinations(ds,2):
        B=do.difference(di); print('PAIR',ni,no,'area',B.area,'nest error',di.difference(do).area,flush=True)
        results=[]
        for side in [0,1]:
            raw=ei.difference(di) if side==0 else do.difference(eo)
            entry=raw.intersection(B); skip=raw.difference(B).area
            z=sample(entry,N,rng); assert np.all(contains_xy(do,z[:,0],z[:,1])) and not np.any(contains_xy(di,z[:,0],z[:,1]));z[:,0]-=.9
            counts=np.zeros(2,int); active=np.arange(N); time=np.zeros(N,int)
            for t in range(1,T+1):
                if len(active)==0:break
                z=G(z,k);assert np.isfinite(z).all()
                inn=contains_xy(di,z[:,0]+.9,z[:,1]);out=~contains_xy(do,z[:,0]+.9,z[:,1]);assert not np.any(inn&out)
                counts += [inn.sum(),out.sum()];end=inn|out;time[active[end]]=t;active=active[~end];z=z[~end]
            time[active]=T; f=entry.area; c=f*counts[1-side]/N; rem=f*len(active)/N;se=f*np.sqrt((counts[1-side]/N)*(1-counts[1-side]/N)/N)
            print('RESULT',ni,no,side,'entry',f,'skip',skip,'counts',counts.tolist(),len(active),'cross',c,'remain',rem,'se',se,'mean',time.mean(),'volume',f*time.mean(),flush=True)
            results.append((c,rem,f*time.mean()))
        print('SUMMARY',ni,no,'C avg',np.mean([x[0] for x in results]),'volume frac',sum(x[2] for x in results)/B.area,flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
