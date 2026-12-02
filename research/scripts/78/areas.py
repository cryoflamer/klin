from cascade import *
# track backward from upper flip at small increments; require primitive orbit
records={0:[(.903687272942688,7,[-.457404122,0]),(.906289858941378,14,[-.45823743,-.0879921]),(.906611714114834,28,[-.46039552,-.0750158]),(.906648412967234,56,[-.46008784,-.07921893])],1:[(1.500003710010073,5,[.74769411,-.64774621]),(1.504284179027634,10,[.75174282,-.68751035]),(1.504841748746497,20,[.75009758,-.69154568]),(1.504905878275890,40,[.74986075,-.69131918]),(1.504913249554993,80,[.74983955,-.69142368])]}
@njit
def samples(z,k,n,kind,N):
 out=np.empty((N,2))
 for i in range(N):
  out[i]=z
  for j in range(n):z,_=step(z,k,kind)
 return out

def area(pts,center,G):
 v=(pts-center)@np.linalg.cholesky(G);th=np.arctan2(v[:,1],v[:,0]);ix=np.argsort(th);xy=v[ix];A=abs(np.sum(xy[:,0]*np.roll(xy[:,1],-1)-xy[:,1]*np.roll(xy[:,0],-1)))/2;gap=max(np.diff(np.r_[th[ix],th[ix][0]+2*np.pi]));return A,gap
for kind,rs in records.items():
 prev={}
 for i in range(1,len(rs)):
  lo=rs[i-1][0];hi,n,z=rs[i];z=np.array(z)
  for k in np.linspace(hi,lo+.35*(hi-lo),301):
   z,J=solve(z,k,n,kind);assert z is not None
   assert np.linalg.norm(it(z,k,n//2,kind)[0]-z)>1e-7
  sister=it(z,k,n//2,kind)[0];v=sister-z;c=np.trace(J)/2;assert abs(c)<1
  G=np.array([[-J[1,0],(J[0,0]-J[1,1])/2],[(J[0,0]-J[1,1])/2,J[0,1]]])/np.sqrt(1-c*c)
  if G[0,0]<0:G=-G
  # numerical roundoff in det correction
  G/=np.sqrt(np.linalg.det(G));print('case',kind,n,k,'tr',2*c,'center',z,'sep',v,'metricarea',np.pi*(v@G@v),flush=True)
  for f in [.005,.01,.02]:
   pts=samples(z+f*v,k,n,kind,16384);assert np.isfinite(pts).all();A,g=area(pts,z,G);Ah,_=area(pts[:8192],z,G);metric=np.einsum('ij,jk,ik->i',pts-z,G,pts-z);print('area',f,A,'ratio',A/prev[f] if f in prev else None,'gap',g,'half',abs(A-Ah)/A,'spread',np.sqrt(max(metric)/min(metric)),flush=True);prev[f]=A
