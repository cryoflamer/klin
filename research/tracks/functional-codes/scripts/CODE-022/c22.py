import sympy as sp
q,Q,k,a=sp.symbols('q Q k a',real=True)
f=sp.Function('f');Phi=sp.Function('Phi');x=(q+Q)/2
L=2*Phi(x)-k*Phi(q)
# Explicit polynomial verification of the infinitesimal scale direction.
cs=sp.symbols('c2:7');ff=q+sum(c*q**j for j,c in enumerate(cs,2));PP=sp.integrate(ff,q);G=q*ff-2*PP
assert sp.expand(sp.diff(G,q)-(q*sp.diff(ff,q)-ff))==0
LL=2*PP.subs(q,x)-k*PP
assert sp.expand(sp.diff(LL,q)-ff.subs(q,x)+k*ff)==0
assert sp.expand(sp.diff(LL,Q)-ff.subs(q,x))==0
assert sp.expand(2*G.subs(q,x)-k*G-q*sp.diff(LL,q)-Q*sp.diff(LL,Q)+2*LL)==0
assert sp.simplify(sp.diff((2*PP.subs(q,a*x)-k*PP.subs(q,a*q))/a**2,a).subs(a,1)-(2*G.subs(q,x)-k*G))==0
print('symbolic polynomial degree 6: scale and generating-function derivatives PASS')
# Finite-path test using exact stored seed tuples, without solving roots again.
import json,sys,pathlib,gzip,base64,hashlib
import mpmath as m
p=pathlib.Path(sys.argv[1]);m.mp.dps=65
read=lambda s:gzip.decompress(base64.b64decode(p.joinpath(s).read_bytes()))
raw=read('state.json.gz.b64') if p.joinpath('state.json.gz.b64').exists() else p.joinpath('c21-result.json').read_bytes()
assert hashlib.sha256(raw).hexdigest()=='a2c4047a005b858df4649b1e0a8ea7f789505aa4030464307d01049a7695df64'
rows=json.loads(raw);orbit=json.loads(pathlib.Path(sys.argv[2]).read_text());mpf=lambda z:m.mp.make_mpf(tuple(z));K=mpf(orbit['K']);s=m.matrix(list(map(mpf,orbit['s'])));v=m.matrix(list(map(mpf,orbit['v'])))
Phi=lambda q:q*q/2+q**3/6
F=lambda q,p:(2*(m.sqrt(1+2*(K*(q+q*q/2)-p))-1)-q,K*(q+q*q/2)-p)
R=lambda z:(2*(m.sqrt(1+2*z[1])-1)-z[0],z[1])
def path(row,T):
 seq=[tuple(s+mpf(row['seed'])*v)]
 for _ in range(row['J']):seq.append(F(*seq[-1]))
 seq+= [R(z) for z in seq[-2::-1]]
 while len(seq)<T+1:seq.append(F(*seq[-1]))
 return seq
def chord(a,b):return (a[1]+b[1])*(b[0]-a[0])/2
fmt=lambda z:m.nstr(z,35)
for extra in [0,2]:
 rr=[r for r in rows if r['extra']==extra and 'seed' in r];T=2*max(r['J'] for r in rr);aa,bb=[path(r,T) for r in rr]
 def moments(seq):
  q=[z[0] for z in seq];mid=[(x+y)/2 for x,y in zip(q,q[1:])];q=q[:-1]
  return [m.fsum(2*(x**(j+1))/(j+1)-K*(y**(j+1))/(j+1) for x,y in zip(mid,q)) for j in range(1,5)]
 delta=[b-a for a,b in zip(moments(aa),moments(bb))];C=chord(aa[0],bb[0])-chord(aa[-1],bb[-1]);A=delta[0]+delta[1]/2+C
 B=(bb[-1][0]*bb[-1][1]-aa[-1][0]*aa[-1][1])-(bb[0][0]*bb[0][1]-aa[0][0]*aa[0][1])+2*C
 D=delta[1]/2;err=abs(D+2*A-B);assert err<m.mpf('1e-43')
 expected=m.mpf(next(r['A'] for r in rows if r['extra']==extra and 'A' in r));assert abs(A-expected)<m.mpf('1e-48')
 print(json.dumps({'extra':extra,'A':fmt(A),'raw_scale_moment':fmt(D),'boundary':fmt(B),'corrected_scale_moment':fmt(D-B),'identity_error':fmt(err),'raw_q3_moment':fmt(delta[2]),'raw_q4_moment':fmt(delta[3])}))
