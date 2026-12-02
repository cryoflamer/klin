from nested import *
k=1.497;kind=1;n=5
z,J=solve(np.array([.74769411,-.64774621]),k,n,kind)
for q in [13,21,34]:
 print('Fibonacci',q,flush=True);find(z,J,k,n,kind,q,np.geomspace(.006,.014,12),20)
for seed,n in [([.74697417,-.66343457],40),([.74688939,-.64389185],25)]:
 z,J=solve(np.array(seed),k,n,kind);C=chart(J);print('child',n,z,'trace',np.trace(J),flush=True)
 for r in np.geomspace(1e-7,.002,24):
  start=z+np.linalg.solve(C,[r,0]);w,spread=freq(start,z,C,k,n,kind,1024);print('r',r,'w',w,'spread',spread,flush=True)
 if n==40:
  for q in [5,6,7,13]:find(z,J,k,n,kind,q,np.geomspace(1e-5,.0015,12),16)
