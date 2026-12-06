"""MAG-025: five fixed-offset symbolic sensitivities from MAG-022.
No interpolation. Run with the MAG-022 script in the same directory.
"""
from pathlib import Path
src=Path(__file__).with_name("MAG-022-symbolic-sensitivity.py").read_text()
# Exact binomial ratio also when all factorial offsets vanish.
src=src.replace("s.factor(facratio(D,a-4)/","s.factor(s.sympify(facratio(D,a-4))/")
src=src[:src.index("for b in (-1,1):")]+src[src.index("x=s.symbols('x'); T1"):src.index("bweight=s.factor")]
exec(compile(src,"MAG-022 stencil","exec"))
def Rnorm(j):
    i=C-2*j; b=1-2*j
    bw=(i-2)*(D-i-2)/(C-2)**2*br(4,2-2*j)
    return s.factor(-4*(res(3,-1,b,3)+dm3*axis(3,0,b))/(i*(D-i)*bw))
expected=["-96302513308/1365","7780042537/910","13349638127/702","1816207954612/85995","148561249204/8085"]
for j in range(5):
    G=s.factor(Rnorm(j)-Rnorm(j+1))
    lim=s.limit(G/m**2,m,s.oo)
    assert lim==-s.Rational(25,1728*(2*j+1)*(2*j+3))
    assert G.subs(m,24)*s.binomial(28,14)==s.Rational(expected[j])
    print(j,"sigma/N",G,"limit",lim,flush=True)
print("PASS: five exact physical slopes and fixed-offset limits")
