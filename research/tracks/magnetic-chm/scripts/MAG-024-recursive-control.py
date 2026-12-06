"""MAG-024. Reproduce recursive central control using MAG-019.
Usage: python MAG-024-recursive-control.py base|b20|control [--direct]
base: b20=b24=0, through D28; b20: only b20, through D30;
control: both b20 and b24, through D30.
Full calculation from the origin; --direct adds independent F^4 tests.
"""
from pathlib import Path
from fractions import Fraction as F
from math import comb
import sys
mode=sys.argv[1] if len(sys.argv)>1 else "control"
assert mode in ("base","b20","control")
a="12931919533/930224956320"
c="7882932929557280679540703354249/1025283226647105137576944883865600"
b16="5879137792694339900785173811802384432019450360800279/1189757981573806285482056156911187900549576452423680000"
def sigma(m):
    p=25*m**8+4*m**7-1204*m**6-4112*m**5+4032*m**4+6144*m**3-7168*m*m+12288*m-36864
    return -F(comb(m+4,(m+4)//2)*p,5184*(m-4)*(m+1)*(m+2)*(m+3)*(m+4)**2)
g24=F("85944463838793409257203271264420816511668705600860932509824610208827831376627061/8300334294691966488716835020536041670302169664162620294924846003283558400000")
g28=F("43607922077019555363859243498440768174569318923650655226279378242430068974710909843700155964943331891317/234222983768791549230607416580825475859327158513763697595248738023361369349049000995460218880000000")
assert sigma(20)==-F(63285392261,21384)
assert sigma(24)==-F(96302513308,1365)
b20=str(-g24/sigma(20)) if mode!="base" else "0"
b24=str(-g28/sigma(24)) if mode=="control" else "0"
src=Path(__file__).with_name("MAG-019-physical-profiles.py").read_text()
replacements=[
("mode=sys.argv[2] if len(sys.argv)>2 else 'zero'","mode=sys.argv[2]; b8=QQ(sys.argv[3]); b12=QQ(sys.argv[4]); b16=QQ(sys.argv[5]); b20=QQ(sys.argv[6]); b24=QQ(sys.argv[7])"),
("target=QQ(1,1000) if mode=='other' and D==10 else QQ(0)","target={10:b8,14:b12,18:b16,22:b20,26:b24}.get(D,QQ(0))"),
("if D>=12:check_direct(q,n,H)",'if D>=24 and "--direct" in sys.argv:check_direct(q,n,H)'),
(""" cand=[]
 for p in ker(n-2):
  pp=p+fit(q+p,n-1);assert not residual(q+pp,n-2);cand.append(pp)""",
""" cand=[]
 small=tr(q,3); esmall=hom(residual(small,n-1),n-1); esmall2=hom(residual(small,n-2),n-2)
 for p in ker(n-2):
  lift=combine(solve(mat(n-1),-vec(hom(residual(small+p,n-2),n-2)-esmall2,n-2)),bs(n-1))
  pp=p+lift;cand.append(pp)"""),
("hom(residual(q+p,n-1),n-1)-E","hom(residual(small+p,n-1),n-1)-esmall"),
("def mul(a,b,n):return tr(a*b,n)", """def mul(a,b,n):
 from math import lcm
 aa=[(i,j,c) for (i,j),c in a.items() if i+j<=n];bb=[(i,j,c) for (i,j),c in b.items() if i+j<=n]
 ad=lcm(*(int(c.denominator) for _,_,c in aa));bd=lcm(*(int(c.denominator) for _,_,c in bb));den=ad*bd
 aa=[(i,j,int(c.numerator)*(ad//int(c.denominator))) for i,j,c in aa]
 bb=sorted([(i,j,int(c.numerator)*(bd//int(c.denominator))) for i,j,c in bb],key=lambda x:x[0]+x[1]);out={}
 for i,j,c in aa:
  for k,l,d in bb:
   if i+j+k+l>n:break
   ij=(i+k,j+l);out[ij]=out.get(ij,0)+c*d
 return R.from_dict({ij:QQ(c,den) for ij,c in out.items() if c})"""),
("J=tr(q.diff(u)*sw(q.diff(u))-q.diff(v)*sw(q.diff(v)),n)","J=mul(q.diff(u),sw(q.diff(u)),n)-mul(q.diff(v),sw(q.diff(v)),n)"),
("return tr(L*J-uni(jseries(b,n),S,n),n)","return mul(L,J,n)-uni(jseries(b,n),S,n)"),
("if D==8:assert H==QQ(13,2916)*u**4*v**4",
"""if D>=22:
  from itertools import combinations
  ss={i:QQ(D-2*i)/bi[i] for i in I}
  t=max(abs(rr[i]-rr[j])/(ss[i]+ss[j]) for i,j in combinations(I,2))
  gaps=[rr[j+2]-rr[j] for j in I[:-1]]
  if D==24:assert F(str(gaps[-1]))==(g24 if mode=="base" else F(0))
  if D==28 and mode!="base":assert F(str(gaps[-1]))==(g28 if mode=="b20" else F(0))
  print("METRICS",D,"M",float(norm),"Delta",float(delta),"min P",float(t*QQ(9,2)),"gaps",[str(g) for g in gaps],flush=True)
 if D==8:assert H==QQ(13,2916)*u**4*v**4""")]
for old,new in replacements:
    assert src.count(old)==1,old
    src=src.replace(old,new)
start=src.index('@lru_cache(None)\ndef jseries')
end=src.index('def residual',start)
src=src[:start]+"""@lru_cache(None)
def jseries(b,n):
 J=mul(root(1-QQ(2,3)*u-QQ(1,3)*u*u,n),sum(i*b[i]*u**(i-1) for i in range(1,n+2)),n)
 jp=J.diff(u); a=inv(sum(b[i]*u**(i-1) for i in range(1,n+2)),n-1); ap=R.one
 out=[J.get((0,0),0)]
 for k in range(1,n+1):
  ap=mul(ap,a,n-1);out.append(sum(ap.get((k-1-i,0),0)*jp.get((i,0),0) for i in range(k))/k)
 return tuple(out)
"""+src[end:]
sys.argv=[sys.argv[0],"28" if mode=="base" else "30",mode,a,c,b16,b20,b24]+(["--direct"] if "--direct" in sys.argv else [])
exec(compile(src,"MAG-019 with MAG-024 recursive control","exec"),globals())
