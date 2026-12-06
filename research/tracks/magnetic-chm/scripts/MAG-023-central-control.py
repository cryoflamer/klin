"""MAG-023: exact central control and next-degree test.
Usage: python MAG-023-central-control.py zero|control [--direct]
Requires MAG-019-physical-profiles.py in the same directory.
"""
from pathlib import Path
from fractions import Fraction as F
import sys
mode=sys.argv[1] if len(sys.argv)>1 else "control"
assert mode in ("zero","control")
a="12931919533/930224956320"
c="7882932929557280679540703354249/1025283226647105137576944883865600"
g0=F(5879137792694339900785173811802384432019450360800279,11061263318690167461501074373008221506196070400000)
sigma=F(-1176177002,10935)
b16=-g0/sigma
b="0" if mode=="zero" else str(b16)
src=Path(__file__).with_name("MAG-019-physical-profiles.py").read_text()
replacements=[
("mode=sys.argv[2] if len(sys.argv)>2 else 'zero'","mode=sys.argv[2]; b8=QQ(sys.argv[3]); b12=QQ(sys.argv[4]); b16=QQ(sys.argv[5])"),
("target=QQ(1,1000) if mode=='other' and D==10 else QQ(0)","target={10:b8,14:b12,18:b16}.get(D,QQ(0))"),
("if D>=12:check_direct(q,n,H)",'if D>=20 and "--direct" in sys.argv:check_direct(q,n,H)'),
(""" cand=[]
 for p in ker(n-2):
  pp=p+fit(q+p,n-1);assert not residual(q+pp,n-2);cand.append(pp)""",
""" cand=[]
 small=tr(q,3); esmall=hom(residual(small,n-1),n-1); esmall2=hom(residual(small,n-2),n-2)
 for p in ker(n-2):
  lift=combine(solve(mat(n-1),-vec(hom(residual(small+p,n-2),n-2)-esmall2,n-2)),bs(n-1))
  pp=p+lift;cand.append(pp)"""),
("hom(residual(q+p,n-1),n-1)-E","hom(residual(small+p,n-1),n-1)-esmall"),
("if D==8:assert H==QQ(13,2916)*u**4*v**4",
"""if D>=20:
  if D==20:assert F(str(rr[c]-rr[c-2]))==(g0 if mode=='zero' else F(0))
  if D==22:
   target=QQ("20430334100416546208096797791403354808147429396745100199/12459407002172604628634810173756460704579253698560000") if mode=='zero' else QQ("29460630532479776081713623410588706601833127141221747481/761893017094416749780697420388115056502524064215597056000")
   assert norm==target,(D,norm,target)
  from itertools import combinations
  ss={i:QQ(D-2*i)/bi[i] for i in I}
  t=max(abs(rr[i]-rr[j])/(ss[i]+ss[j]) for i,j in combinations(I,2))
  print('METRICS',D,'M',float(norm),'Delta',float(delta),'gaps',[str(rr[j+2]-rr[j]) for j in I[:-1]],'min P norm',float(t*QQ(9,2)),flush=True)
 if D==8:assert H==QQ(13,2916)*u**4*v**4""")]
for old,new in replacements:
 assert src.count(old)==1,old
 src=src.replace(old,new)
start=src.index('@lru_cache(None)\ndef jseries')
end=src.index('def residual',start)
src=src[:start]+"""@lru_cache(None)
def jseries(b,n):
 J=tr(root(1-QQ(2,3)*u-QQ(1,3)*u*u,n)*sum(i*b[i]*u**(i-1) for i in range(1,n+2)),n)
 jp=J.diff(u); a=inv(sum(b[i]*u**(i-1) for i in range(1,n+2)),n-1); ap=R.one
 out=[J.get((0,0),0)]
 for k in range(1,n+1):
  ap=mul(ap,a,n-1);out.append(sum(ap.get((k-1-i,0),0)*jp.get((i,0),0) for i in range(k))/k)
 return tuple(out)
"""+src[end:]
sys.argv=[sys.argv[0],"22",mode,a,c,b]+(["--direct"] if "--direct" in sys.argv else [])
exec(compile(src,"MAG-019 with MAG-023 controls","exec"),globals())
