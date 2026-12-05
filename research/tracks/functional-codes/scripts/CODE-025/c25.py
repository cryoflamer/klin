import c23 as c
import sys,json,gzip,base64,hashlib
from pathlib import Path
m=c.m;mp=m.mpf;load=lambda x:m.mp.make_mpf(tuple(x));exact=lambda x:list(x._mpf_)
raw=gzip.decompress(base64.b64decode(Path(sys.argv[1]).read_bytes()));assert hashlib.sha256(raw).hexdigest()=='425dfcae12cfc7fb7c3210a89ebbdf0e49850260212433618ecd53e2cd3c1d6f'
files=json.loads(raw);base={n:json.loads(files[f'c23-{n}.json']) for n in (17,72)}
c.g=lambda q:q**5;c.gp=lambda q:5*q**4;c.G=lambda q:q**6/6
beta=c.K/(2*(2*c.K-1));rows=[]
for n in (17,72):
 s,mu,v,ds,dv=c.setup(n)
 for extra in (0,2):
  row=next(r for r in base[n] if r['extra']==extra);T=2*max(r['J'] for r in row['seeds']);paths=[];diffs=[];seeds=[]
  for r in row['seeds']:
   t=load(r['t']);J,rr=r['J'],r['r'];half=c.path(s,v,t,J);assert abs(c.gfix(half[-1],rr))<mp('1e-43');seq=half+[c.R(z,rr) for z in half[-2::-1]]
   while len(seq)<T+1:seq.append(c.F(*seq[-1]))
   d0,dT,dt=c.tangent(seq,ds,dv,v,t,J,rr);paths.append(seq);diffs.append((d0,dT));seeds.append(dict(J=J,r=rr,t=r['t'],dt=exact(dt)))
  a,b=paths;(da0,daT),(db0,dbT)=diffs
  A=m.fsum(2*(c.Phi((y[0]+Y[0])/2)-c.Phi((x[0]+X[0])/2))-c.K*(c.Phi(y[0])-c.Phi(x[0])) for x,X,y,Y in zip(a,a[1:],b,b[1:]))+c.chord(a[0],b[0])-c.chord(a[-1],b[-1]);assert abs(A-load(row['A']))<mp('1e-45')
  raw=m.fsum(2*(c.G((y[0]+Y[0])/2)-c.G((x[0]+X[0])/2))-c.K*(c.G(y[0])-c.G(x[0])) for x,X,y,Y in zip(a,a[1:],b,b[1:]));bound=c.E(a[-1],b[-1],daT,dbT)-c.E(a[0],b[0],da0,db0);resp=(raw+bound)/A
  rows.append(dict(n=n,extra=extra,A=exact(A),raw=exact(raw),boundary=exact(bound),cubic=row['normalized'],quintic=exact(resp),seeds=seeds));print(n,extra,*[m.nstr(x,22) for x in (load(row['normalized']),resp,raw,bound)],flush=True)
for extra in (0,2):
 r,s=[x for x in rows if x['extra']==extra];J=m.matrix([[-2,load(r['cubic']),load(r['quintic'])],[-2,load(s['cubic']),load(s['quintic'])],[2,-mp('1.5')/beta,0]]);target=m.matrix([0,m.log(mp('1.01')),0]);sol=m.lu_solve(J,target);print('rank',extra,'beta',m.nstr(beta,22),'det',m.nstr(m.det(J),22),'linear',*[m.nstr(x,22) for x in sol],flush=True)
Path(sys.argv[2]).write_text(json.dumps(rows,separators=(',',':'))+'\n')
