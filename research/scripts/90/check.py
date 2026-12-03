from wedge import *
import json,glob,sys
@njit
def liftwind(o,k,cen,C):
 total=0.
 for z in o:
  v=C@(z-cen);ang=np.arctan2(v[1],v[0]);prev=0.;lift=0.
  for j in range(1,65):
   w,_=it(cen+(j/64.)*(z-cen),k,7)
   if not np.isfinite(w[0]):return np.nan
   v=C@(w-cen);a=(np.arctan2(v[1],v[0])-ang+np.pi)%(2*np.pi)-np.pi
   if j==1:lift=a if a<0 else a-2*np.pi
   else:lift+=(a-prev+np.pi)%(2*np.pi)-np.pi
   prev=a
  total+=lift
 return total/(2*np.pi)
if __name__=='__main__':
 D={(d['q'],d['k']):d for f in glob.glob(sys.argv[1]+'/*.out') for l in open(f) if l.startswith('{') for d in [json.loads(l)]}
 K='0.90204825'; print('unique',len(D),'max closure',max(float(d['err']) for d in D.values()))
 for q,m in [(89,233),(233,377),(377,987),(987,1597),(233,1597),(89,1597)]:
  a,b=D[q,K],D[m,K];g=float(b['gap'])/float(a['gap']);d=(float(b['dg'])/float(b['gap']))/(float(a['dg'])/float(a['gap']));print(q,m,g,d,-np.log(g)/np.log(d))
 for q in [233,377,987,1597]:
  a,b=D[q,'0.902048'],D[q,K];R=max(map(float,a['R']));S=max(map(float,b['R']));print('threshold',q,.902048+(.90204825-.902048)*np.log(.25/R)/np.log(S/R))
 cen,J,C=parent(float(K),7)
 for q in [89,233,377,987,1597]:
  d=D[q,K];print('check',q)
  for x in map(float,d['x']):
   z=np.array([x,0.]);w,J=it(z,float(K),7*q);o=orbit(z,float(K),7*q);t=np.sqrt(1+2*o[:,0])-1+o[:,1];print(liftwind(o[::7],float(K),cen,C),np.linalg.norm(w-z),min(o[:,0]),min(t))
