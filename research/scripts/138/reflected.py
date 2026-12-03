from iterate import *

def reflect(pair):
 return [Poly(np.array([[p.eval(-x,-z)[0] for z in nodes(len(p.cs[0])-1,p.R)] for x in nodes(len(p.cs[0])-1,p.R)]),p.R) for p in pair]
if __name__=='__main__':
 m,n,R,q,steps=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5]);pairs,meta=load(sys.argv[6],n,R);_,exact=load(sys.argv[7],2,R) if False else ({},{})
 for l in Path(sys.argv[7]).read_text().splitlines():
  a=l.split()
  if a[0]=='META':exact[int(a[3])]=[int(a[2]),*map(float,a[4:])]
 p=pairs[q];sign=(-1)**meta[q][0];qs=sorted(exact);qprev=qs[qs.index(q)-1];history=[p];areas=[]
 for i in range(steps):
  try:p,area=step(p,m,n,R,sign)
  except Exception as e:print('FAIL_STEP',i+1,repr(e),flush=True);break
  qnext=m*q+qprev;qprev,q=q,qnext;areas.append(area);print('RESULT',q,res(p[0]),'area relative error',area/(exact[q][2]/exact[qprev][2])-1 if q in exact else None,flush=True)
  if q in exact:print('RESIDUE_ERR',res(p[0])-exact[q][3],flush=True)
  for c in (2,3,6):
   if len(history)>=c:
    old=history[-c];print('REFLECTED_CYCLE',c,diff(p,reflect(old) if c%2 else old,R),'scale',np.prod(areas[-c:])**(-1/c),flush=True)
  history.append(p);sign=-sign
