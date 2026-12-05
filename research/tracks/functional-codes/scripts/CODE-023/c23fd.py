from c23 import *
# Directly recompute the perturbed map and symmetric roots; no sensitivity formula.
def area(n,e,rows):
 ff=lambda q:f(q)+e*g(q);fp=lambda q:1+q+e*gp(q);PP=lambda q:Phi(q)+e*G(q)
 def inv(p):
  x=m.sqrt(1+2*p)-1
  for _ in range(12):
   dx=(ff(x)-p)/fp(x);x-=dx
   if abs(dx)<m.mpf('1e-60'):return x
  raise ValueError('inverse')
 def step(z):
  q,p=z;P=K*ff(q)-p;return (2*inv(P)-q,P)
 def rev(z,r):
  q,p=z;return (q,K*ff(q)-p) if r==1 else (2*inv(p)-q,p)
 def fix(z,r):return z[1]-(K/2 if r==1 else 1)*ff(z[0])
 kind,rt,_=config[n];seed=lambda t:(inv(t),t) if kind==2 else (t,K*ff(t)/2)
 def shot(t):
  z=seed(t)
  for _ in range(n//2):z=step(z)
  return fix(z,1)
 rt=m.findroot(shot,(m.mpf(rt),m.mpf(rt)+m.mpf('1e-10')),tol=m.mpf('1e-56'));s=m.matrix(seed(rt));z=tuple(s);M=m.eye(2)
 for _ in range(n):
  Z=step(z);a=K*fp(z[0]);b=fp((z[0]+Z[0])/2);M=m.matrix([[2*a/b-1,-2/b],[a,-1]])*M;z=Z
 assert m.norm(m.matrix(z)-s)<m.mpf('1e-45')
 tr=M[0,0]+M[1,1];mu=(tr+m.sqrt(tr*tr-4))/2;v=m.matrix([M[0,1],mu-M[0,0]]);v/=m.norm(v);v=v if v[0]>0 else -v
 def pp(t,J):
  seq=[tuple(s+t*v)]
  for _ in range(J):seq.append(step(seq[-1]))
  return seq
 T=2*max(r['J'] for r in rows);seqs=[]
 for r in rows:
  J=r['J'];Rr=r['r'];t=m.mp.make_mpf(tuple(r['t']));guess=t # use stored unperturbed seed only
  t=m.findroot(lambda t:fix(pp(t,J)[-1],Rr),(guess*(1-m.mpf('1e-5')),guess*(1+m.mpf('1e-5'))),tol=m.mpf('1e-55'))
  seq=pp(t,J);assert abs(fix(seq[-1],Rr))<m.mpf('1e-45');seq += [rev(z,Rr) for z in seq[-2::-1]]
  while len(seq)<T+1:seq.append(step(seq[-1]))
  seqs.append(seq)
 a,b=seqs
 return m.fsum(2*(PP((y[0]+Y[0])/2)-PP((x[0]+X[0])/2))-K*(PP(y[0])-PP(x[0])) for x,X,y,Y in zip(a,a[1:],b,b[1:]))+chord(a[0],b[0])-chord(a[-1],b[-1])
if __name__=='__main__':
 n=int(sys.argv[1]);row=json.load(open('/tmp/c23-'+str(n)+'.json'))[0];ref=m.mp.make_mpf(tuple(row['response']))
 for e in map(m.mpf,['1e-12','1e-14']):
  ap=area(n,e,row['seeds']);am=area(n,-e,row['seeds']);fd=(ap-am)/(2*e)
  print(n,m.nstr(e,4),*[m.nstr(x,23) for x in (ap,am,fd,abs(fd/ref-1))],flush=True)
