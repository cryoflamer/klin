import sys,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'89'))
from gaps import mp,solve
mp.mp.dps=40
q=int(sys.argv[1]);n=5*q;xs=list(map(mp.mpf,sys.argv[2:4]));kinds=[1,2] if n%2==0 else [2,2];ks=sys.argv[4:];old=mp.mpf(ks[0]);sl=[mp.mpf(0)]*2
for K in ks:
 k=mp.mpf(K)
 try:rs=[solve(x+(k-old)*v,k,n,kind) for x,v,kind in zip(xs,sl,kinds)]
 except Exception as e:print('FAIL',q,K,e,flush=True);break
 xs=[v[0] for v in rs];sl=[v[2] for v in rs];old=k;a,b=[v[1] for v in rs];gap=a[0]-b[0];dg=mp.sign(gap)*(a[1]-b[1]);print(json.dumps(dict(q=q,k=K,roots=[mp.nstr(x,32) for x in xs],R=[mp.nstr(v[2],15) for v in [a,b]],gap=mp.nstr(abs(gap),20),dg=mp.nstr(dg,20),err=mp.nstr(max(a[3],b[3]),6),sep=mp.nstr(min(a[4],b[4]),8))),flush=True)
