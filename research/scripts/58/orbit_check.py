from refine import *
for T,d in [(.08,.02),(.15,-.1),(.3,-.1)]:
 p=Problem(T,10,9,9,sym=False);x=np.load(f'asym_{T}_{d}.npy');vs=np.array([.1,.3,.5,.8,.95]+[(2*np.pi*f-2*phi)/T for f in [3/20,4/25,1/6,1/5] if 0<(2*np.pi*f-2*phi)/T<1]);print(T,vs,orbit(p,x,vs,[100,1000,10000]));print('coef',p.decode(x)[2:],flush=True)
