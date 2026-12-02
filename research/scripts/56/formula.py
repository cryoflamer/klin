from check import *
phi=np.arccos(T(-1))/7;s=np.sin(phi);c=np.cos(phi)
def cp(n):return np.array([T(comb(n,j))/T(2)**n for j in range(n+1)])
ks=np.arange(-7,8,2,dtype=T)
G=448*s*s*np.convolve(cp(6),cp(7)/(c+np.cos(ks*phi)))
h=cp(13);K=G[-1]-G[7]*h[-1]/h[7]
print('analytic K',K,'difference',K-(E(1,7,{3:1})-E(1,7)))
assert abs(K-(E(1,7,{3:1})-E(1,7)))<1e-17
for dt in [np.float64,np.longdouble]:
 e=E(1,7,T=dt);k=E(1,7,{3:1},dt)-e;d=np.sqrt(-e/k);print(dt,d,E(1,7,{3:d},dt))
