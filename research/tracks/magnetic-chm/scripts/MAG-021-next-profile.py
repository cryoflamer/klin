"""Reproduce the D=18 holdout test after MAG-020, exact QQ.
Usage: python MAG-021-next-profile.py zero|opt
"""
from pathlib import Path
import sys
mode=sys.argv[1] if len(sys.argv)>1 else "opt"
assert mode in ("zero","opt")
a,c=("0","0") if mode=="zero" else ("12931919533/930224956320","7882932929557280679540703354249/1025283226647105137576944883865600")
src=Path(__file__).with_name("MAG-019-physical-profiles.py").read_text()
replacements=[
("mode=sys.argv[2] if len(sys.argv)>2 else 'zero'","mode=sys.argv[2]; b8=QQ(sys.argv[3]); b12=QQ(sys.argv[4])"),
("if D>=12:check_direct(q,n,H)","# scalar residual test, as in MAG-020 holdout run"),
("target=QQ(1,1000) if mode=='other' and D==10 else QQ(0)","target={10:b8,14:b12}.get(D,QQ(0))"),
("if D==8:assert H==QQ(13,2916)*u**4*v**4", """if D==18:
  expected=[QQ(-9781846294912612933,10166151662508441600),QQ(135679703108230422437,11730174995202048000),QQ(17294047542130603,222162405212160)] if mode=='zero' else [QQ(101456276900801161031574471363762853,103643830815302564147378204420205772800),QQ(6482647841092198382245342274199379,956712284448946745975798810032668672),QQ(-1335213126430494127148312249596507,388276089467916698853814452123648000)]
  assert [hi[i] for i in I]==expected
  print('D18 EXACT PASS',mode,'M',float(norm),'Delta',float(delta),flush=True)
 if D==8:assert H==QQ(13,2916)*u**4*v**4""")]
for old,new in replacements:
 assert src.count(old)==1,old
 src=src.replace(old,new)
sys.argv=[sys.argv[0],"18",mode,a,c]
exec(compile(src,"MAG-019 with MAG-021 holdout control","exec"),globals())
