from curve import *
z=np.load(output/'curve_1.4974.npy')
for N in [1025,2049]:
 z,lam,err,j=fit(ev(z,np.arange(N)/N),1.4974);print(N,1.4974,lam,err,j,diag(z,1.4974),flush=True)
 if N==1025:np.save(output/'curve1025.npy',z)
z=np.load(output/'curve1025.npy')
for k in [1.497425,1.49744,1.49745,1.49746]:
 z,lam,err,j=fit(z,k);print(len(z),k,lam,err,j,diag(z,k),flush=True)
 if k==1.49746:np.save(output/'curvecrit1025.npy',z)
for N in [2049]:
 z,lam,err,j=fit(ev(z,np.arange(N)/N),1.49746);print(N,1.49746,lam,err,j,diag(z,1.49746),flush=True)
