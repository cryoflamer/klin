import sys,json,gzip,base64,hashlib
from pathlib import Path
from c23 import *
mp=m.mpf; exact=lambda x:list(x._mpf_); load=lambda x:m.mp.make_mpf(tuple(x)); fmt=lambda x:m.nstr(x,22)
raw=gzip.decompress(base64.b64decode(Path(sys.argv[1]).read_bytes()))
assert hashlib.sha256(raw).hexdigest()=='425dfcae12cfc7fb7c3210a89ebbdf0e49850260212433618ecd53e2cd3c1d6f'
files=json.loads(raw);base={n:json.loads(files[f'c23-{n}.json']) for n in (17,72)}
raw=Path(sys.argv[2]).read_bytes();assert hashlib.sha256(raw).hexdigest()=='94f55d3db07afa2572a949ec0b85bffcca9ef324f86d80d9d7487c2facaa79d7';rank=json.loads(raw)
raw=Path(sys.argv[3]).read_bytes();assert hashlib.sha256(raw).hexdigest()=='b28b44951a24ac326e1ff62500ae314168a3525830347e2b83066e2b265a5957';quart=json.loads(raw)
def trace(n,e,d,extra,guess=None):
 a=mp(1)
 ff=lambda q:q+a*q*q/2+e*q**4+d*q**5;fp=lambda q:1+a*q+4*e*q**3+5*d*q**4;PP=lambda q:q*q/2+a*q**3/6+e*q**5/5+d*q**6/6
 def inv(p):
  x=(m.sqrt(1+2*a*p)-1)/a
  for _ in range(16):
   dx=(ff(x)-p)/fp(x);x-=dx
   if abs(dx)<mp('1e-60'):
    assert fp(x)>0;return x
  raise ValueError('inverse')
 def step(z):
  q,p=z;P=K*ff(q)-p;return 2*inv(P)-q,P
 def rev(z,r):
  q,p=z;return (q,K*ff(q)-p) if r==1 else (2*inv(p)-q,p)
 def fix(z,r):return z[1]-(K/2 if r==1 else 1)*ff(z[0])
 def DF(z,Z):
  u=K*fp(z[0]);v=fp((z[0]+Z[0])/2);return m.matrix([[2*u/v-1,-2/v],[u,-1]])
 kind,rt,_=config[n];seed=lambda t:(inv(t),t) if kind==2 else (t,K*ff(t)/2)
 def shot(t):
  z=seed(t)
  for _ in range(n//2):z=step(z)
  return fix(z,1)
 qguess=mp(rt)/a if guess is None else load(guess['rt'])*load(guess['a'])/a
 rt=m.findroot(shot,(qguess,qguess+mp('1e-8')),tol=mp('1e-55'));s=m.matrix(seed(rt));z=tuple(s);M=m.eye(2);orb=[]
 for _ in range(n):
  orb.append(z);Z=step(z);M=DF(z,Z)*M;z=Z
 closure=m.norm(m.matrix(z)-s,m.inf);assert closure<mp('1e-45')
 tr=M[0,0]+M[1,1];mu=(tr+m.sqrt(tr*tr-4))/2;assert mu>1
 v=m.matrix([M[0,1],mu-M[0,0]]);v/=m.norm(v);v=v if v[0]>0 else -v
 def pp(t,J):
  seq=[tuple(s+t*v)]
  for _ in range(J):seq.append(step(seq[-1]))
  return seq
 row=next(r for r in base[n] if r['extra']==extra);rankrow=next(r for r in rank if r['n']==n and r['extra']==extra);T=2*max(r['J'] for r in row['seeds']);seqs=[];seeds=[]
 for i,r in enumerate(row['seeds']):
  J,rr=r['J'],r['r'];t0=load(r['t']);dt=load(next(z for z in quart if z['n']==n and z['extra']==extra)['seeds'][i]['dt']);dd=load(rankrow['seeds'][i]['dt'])
  tg=(t0+e*dt+d*dd)/a if guess is None else (load(guess['seeds'][i]['t'])*load(guess['a'])+(e-load(guess['e']))*dt+(d-load(guess['d']))*dd)/a
  t=m.findroot(lambda t:fix(pp(t,J)[-1],rr),(tg*(1-mp('1e-6')),tg*(1+mp('1e-6'))),tol=mp('1e-53'));assert abs(t/tg-1)<mp('.02')
  seq=pp(t,J);assert abs(fix(seq[-1],rr))<mp('1e-43')
  u=v.copy()
  for z,Z in zip(seq,seq[1:]):u=DF(z,Z)*u;u/=m.norm(u)
  q,p=seq[-1];w=(m.matrix([[1,0],[K*fp(q),-1]]) if rr==1 else m.matrix([[-1,2/fp(inv(p))],[0,1]]))*u
  det=(u[0]*w[1]-u[1]*w[0])/m.norm(w);center=[exact(x) for x in seq[-1]]
  seq += [rev(z,rr) for z in seq[-2::-1]]
  while len(seq)<T+1:seq.append(step(seq[-1]))
  phase=((int(rr==2) if kind==1 else -int(rr==1))-2*J+T)%n
  enddist=m.norm(m.matrix(seq[-1])-m.matrix(orb[phase]));assert enddist<mp('1e-5')
  defect=max(max(abs(Z[1]-K*ff(z[0])+z[1]),abs(Z[1]-ff((z[0]+Z[0])/2))) for z,Z in zip(seq,seq[1:]));assert defect<mp('1e-42')
  seqs.append(seq);seeds.append(dict(J=J,r=rr,t=exact(t),center=center,det=exact(det),endphase=phase,enddist=exact(enddist),defect=exact(defect)))
 u,w=seqs;A=m.fsum(2*(PP((y[0]+Y[0])/2)-PP((x[0]+X[0])/2))-K*(PP(y[0])-PP(x[0])) for x,X,y,Y in zip(u,u[1:],w,w[1:]))+chord(u[0],w[0])-chord(u[-1],w[-1])
 qs=[z[0] for path in seqs+[orb] for z in path];qmin,qmax=min(qs),max(qs);radius=max(abs(qmin),abs(qmax));reg=1+qmin-4*abs(e)*radius**3-5*abs(d)*radius**4;assert reg>0
 return dict(n=n,extra=extra,e=exact(e),d=exact(d),a=exact(a),rt=exact(rt),s=[exact(x) for x in s],v=[exact(x) for x in v],mu=exact(mu),A=exact(A),closure=exact(closure),qmin=exact(qmin),qmax=exact(qmax),min_fp=exact(reg),seeds=seeds)
A0={n:load(base[n][0]['A']) for n in (17,72)};last={};out=[];target=m.matrix([0,m.log(mp('1.01'))]);r,s=[x for x in quart if x['extra']==0]
J=m.matrix([[load(r['quartic']),load(r['quintic'])],[load(s['quartic']),load(s['quintic'])]])
def save(rows):
 out.extend(rows);Path(sys.argv[4]).write_text(json.dumps(out,separators=(',',':'))+'\n')
x=m.lu_solve(J,target);prevx=m.zeros(2,1);prevy=-target
for i in range(8):
 e,d=x;assert abs(e)<mp('.002') and abs(d)<mp('.002')
 rows=[trace(n,e,d,0,last.get(n)) for n in (17,72)]
 y=m.matrix([m.log(load(r['A'])/A0[r['n']]) for r in rows])-target
 for r in rows:last[r['n']]=r
 save(rows);print('solve',i,fmt(e),fmt(d),*[fmt(t) for t in y],flush=True)
 if m.norm(y,m.inf)<mp('1e-21'):break
 dx=x-prevx;dy=y-prevy;J+=(dy-J*dx)*dx.T/(dx.T*dx)[0];prevx=x.copy();prevy=y.copy();x=x-m.lu_solve(J,y)
assert m.norm(y,m.inf)<mp('1e-21')
print('coeffs',fmt(e),fmt(d),'beta',fmt(K/(2*(2*K-1))),flush=True)
for extra in (0,2):
 for n in (17,72):
  r=trace(n,e,d,extra,last[n] if extra==0 else None);save([r]);ref=load(next(z for z in base[n] if z['extra']==extra)['A']);ratio=load(r['A'])/ref
  print('verify',n,extra,fmt(load(r['A'])),fmt(ratio),'fp_lower_bound',fmt(load(r['min_fp'])),'mu',fmt(load(r['mu'])),'det',*[fmt(load(z['det'])) for z in r['seeds']],flush=True)
