# Reuse the same solver without executing the metallic loop.
from kinks import get,mp,np
for K in ['.3','.2','.1','.05','.025']:
 h=mp.acosh(1+mp.mpf(K)/2); q=int(2*np.ceil(42/float(h)))
 a=get(q,K,True);b=get(q+40,K,True);w=b[1];print('K',K,'q',q,q+40,'gap',mp.nstr(w,25),'diff',mp.nstr(abs(w-a[1]),8),'pref',mp.nstr(w*mp.exp(mp.pi**2/h),15),'res',mp.nstr(max(a[2],b[2]),5),flush=True)
