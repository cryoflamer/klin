from standard import *
for m,Klo,Khi in [(1,.9715,.9718),(2,.956,.959),(3,.890,.893)]:
 pq=[(p,q) for p,q in conv(m,19) if 25<=q<=14000];print('class',m,pq,flush=True);Us={}
 for p,q in pq:
  u=[None,None]
  for K in np.linspace(0,Klo,160):u=[solve(p,q,j,K,u[j]) for j in range(2)]
  Us[q]=u
 def R(p,q,K):
  u=[solve(p,q,j,K,Us[q][j]) for j in range(2)];return max(getR(p,q,j,K,u[j]) for j in range(2))
 for (p,q),(P,Q) in zip(pq,pq[1:]):
  # avoid far supercritical endpoint high period
  mid=(Klo+Khi)/2
  try:
   fn=lambda K:R(P,Q,K)-R(p,q,K)
   k=brentq(fn,Klo,Khi,xtol=1e-13);print(q,Q,'cross',repr(k),'R',R(P,Q,k),flush=True)
  except Exception as e: print(q,Q,'fail',str(e)[:140],flush=True)
