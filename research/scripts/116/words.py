from tail import *
for m,K in enumerate(KS,4):
 for p,q in [(m,m*m+1),(m*m+1,m**3+2*m)]:
  for j in range(2):
   X=orbit(p,q,j,K);ph=j/2 if q%2 or j==0 else p/(2*q)
   u=X-np.arange(q)*p/q-ph;f=(np.arange(q)*p%q)/q+ph;f%=1;hull=(f+u)[np.argsort(f)];gap=min(np.diff(np.r_[hull,hull[0]+1]))
   for s in [.47,.53]:
    ids,N=partition(X,p,s);word=np.diff(np.arange(p+1)*q//p);match=any(np.array_equal(N,np.roll(word,k)) for k in range(p));print(m,p,q,j,s,gap,match,flush=True)
