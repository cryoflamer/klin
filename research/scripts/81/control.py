from sweep import *
Jref=.0002754011086084264/(2*np.pi)
Jbase=.0002164474303616655/(2*np.pi)
for k,J in [(1.49746,Jref),(1.497,Jbase)]:
 for r in [.8,1,1.2,2.]:
  for box,ext in [(1.25,0),(1.5,0),(1.25,1)]:
   run(k,r*J,T=128,box=box,ext=ext,nstates=2)
