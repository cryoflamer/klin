import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'83'))
from local import DATA,barrier,np,shapely
from shapely.affinity import translate
from shapely.ops import unary_union
from functools import reduce

def analyse(m):
 ds=[];es=[];os=[];ns=[]
 for args in DATA:
  k,d,e,c,*_=barrier(*args,m=m)
  d=translate(d,xoff=c[0]+.9,yoff=c[1]);e=translate(e,xoff=c[0]+.9,yoff=c[1]);o=e.difference(d)
  ds.append(d);es.append(e);os.append(o);ns.append(args[0]);print('single',args[0],d.area,o.area,d.difference(e).area,flush=True)
 areas=np.array([o.area for o in os]); print('sum',areas.sum(),'mean',areas.mean(),'harmonic',len(areas)/sum(1/areas),'geometric',np.exp(np.mean(np.log(areas))),'participation',areas.sum()**2/(areas@areas),flush=True)
 for i in range(len(ds)):
  for j in range(i+1,len(ds)):
   print('pair',ns[i],ns[j],'D_i_minus_D_j',ds[i].difference(ds[j]).area,'D_j_minus_D_i',ds[j].difference(ds[i]).area,'out_intersection',os[i].intersection(os[j]).area,flush=True)
 for n in range(1,len(ds)+1):
  u=unary_union(os[:n]); d=unary_union(ds[:n]);e=unary_union(es[:n]);di=reduce(lambda a,b:a.intersection(b),ds[:n]);ei=reduce(lambda a,b:a.intersection(b),es[:n]);print('prefix',n,'sum',areas[:n].sum(),'event_union',u.area,'union_D_area',d.area,'union_D_flux',e.difference(d).area,'intersection_D_area',di.area,'intersection_D_flux',ei.difference(di).area,flush=True)
 print('versions',np.__version__,shapely.__version__)
if __name__=='__main__':analyse(int(sys.argv[1]))
