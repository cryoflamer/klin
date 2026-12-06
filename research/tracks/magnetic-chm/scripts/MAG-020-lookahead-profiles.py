"""Reproduce MAG-020 using the retained MAG-019 algorithm.
Usage: python MAG-020-lookahead-profiles.py a c [--direct]
Example: python MAG-020-lookahead-profiles.py 0 0
The exact minimax pair is printed by --optimum.
"""
from fractions import Fraction as F
from pathlib import Path
import sys

a_star=F(12931919533,930224956320)
def balance(a):
    return -F(10084704,9403669)*a*a+F(11970376744087,8774751617280)*a-F(79302746105126249,7164409200476774400)
def gaps(a,c):
    return {
        12: (F(14533344)*a-306391)/14171760,
        14: (F(2753469508320)*a-38011397639)/36279705600,
        16: (-(3851278242958540800*a*a+933108284772528480*a-787836191682355200*c-7658258662236407)/284432891904000,
             -(10005609611663769600*a*a-2229834369014310240*a+1447658535162470400*c+17936232850024967)/511979205427200)
    }
c_star=balance(a_star)
g=gaps(a_star,c_star)
assert g[12]==-g[14]==-F(780193218223,105958436430825)
assert g[16][0]==g[16][1]
assert abs(g[16][0])<g[14]
if "--optimum" in sys.argv:
    print(a_star,c_star)
    print(g)
    sys.exit(0)
a=F(sys.argv[1]) if len(sys.argv)>1 else a_star
c=F(sys.argv[2]) if len(sys.argv)>2 else c_star
direct="--direct" in sys.argv
# Use precisely the previous gauge and induction, with two independently assigned b coefficients.
src=Path(__file__).with_name("MAG-019-physical-profiles.py").read_text()
replacements=[
    ("mode=sys.argv[2] if len(sys.argv)>2 else 'zero'",
     "mode=sys.argv[2]; b8=QQ(mode); b12=QQ(sys.argv[3])"),
    ("if D>=12:check_direct(q,n,H)",
     'if D>=12 and "--direct" in sys.argv:check_direct(q,n,H)'),
    ("target=QQ(1,1000) if mode=='other' and D==10 else QQ(0)",
     "target={10:b8,14:b12}.get(D,QQ(0))"),
    ("if D==8:assert H==QQ(13,2916)*u**4*v**4",
     """if D in (12,14,16):
  predicted=gaps(F(str(b8)),F(str(b12)))[D]
  if not isinstance(predicted,tuple):predicted=(predicted,)
  measured=tuple(F(str(rr[i+2]-rr[i])) for i in I[:-1])
  assert measured==predicted,(D,measured,predicted)
  print('EXACT GAPS PASS',D,measured,flush=True)
 if D==8:assert H==QQ(13,2916)*u**4*v**4""")
]
for old,new in replacements:
    assert src.count(old)==1,old
    src=src.replace(old,new)
sys.argv=[sys.argv[0],"16",str(a),str(c)]+(["--direct"] if direct else [])
exec(compile(src,"MAG-019 with MAG-020 parameter control","exec"),globals())
