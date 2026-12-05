from c20 import *
import json
ss=lambda x:m.nstr(x,38)
def path(t,J):
 z=tuple(s+t*v);seq=[z]
 for _ in range(J):z=F(*z);seq.append(z)
 return seq
def action(seq):return m.fsum(2*Phi((a[0]+b[0])/2)-K*Phi(a[0]) for a,b in zip(seq,seq[1:]))
def chord(a,b):return (a[1]+b[1])*(b[0]-a[0])/2
out=[];seeds=[]
for extra in [0,2]:
 fulls=[];ts=[]
 for i,(J,lo,hi) in enumerate([(23750,'4.7790332622379264e-11','4.7823195744150735e-11'),(24396,'3.165453983258678e-11','3.1687402954358244e-11')]):
  J+=extra*n
  if extra:lo=seeds[i]/mu**extra*(1-m.mpf('1e-5'));hi=seeds[i]/mu**extra*(1+m.mpf('1e-5'))
  lo,hi=m.mpf(lo),m.mpf(hi)
  fun=lambda t:g(path(t,J)[-1],2)
  gl,gh=fun(lo),fun(hi);assert gl*gh<0,(gl,gh)
  t=m.findroot(fun,(lo,hi),tol=m.mpf('1e-53'));assert lo<t<hi
  seq=path(t,J);assert abs(g(seq[-1],2))<m.mpf('1e-45')
  u=v.copy()
  for a,b in zip(seq,seq[1:]):u=DF(a,b)*u
  u/=m.norm(u);q,p=seq[-1];w=m.matrix([[-1,2/m.sqrt(1+2*p)],[0,1]])*u;D=(u[0]*w[1]-u[1]*w[0])/m.norm(w)
  full=seq+[R(z,2) for z in seq[-2::-1]]
  assert (h*(1-2*J))%n==1
  while len(full)<2*(24396+extra*n)+1:full.append(F(*full[-1]))
  margin=float(min(phy(*np.array(full,dtype=float).T)));assert margin>0
  defect=max(max(abs(x-y) for x,y in zip(F(*z),Z)) for z,Z in zip(full,full[1:]));assert defect<m.mpf('1e-44')
  fulls.append(full);ts.append(t)
  d={'extra':extra,'J':J,'seed':list(t._mpf_),'seed_decimal':ss(t),'bracket':[ss(lo),ss(hi)],'sign_values':[ss(gl),ss(gh)],'det':ss(D),'margin':margin,'defect':ss(defect),'enddist':ss(m.norm(m.matrix(full[-1])-m.matrix(orb[(2*(24396+extra*n)+1-2*J)%n]))),'endphase':(1-2*J+2*(24396+extra*n))%n}
  print('element',json.dumps(d),flush=True);out.append(d)
  with open('/tmp/c21-result.json','w') as w:json.dump(out,w,indent=2);w.write('\n')
 a,b=fulls;A=action(b)-action(a)+chord(a[0],b[0])-chord(a[-1],b[-1]);print('A',extra,ss(A),flush=True);out.append({'extra':extra,'A':ss(A)})
 if extra==0:seeds=ts
 with open('/tmp/c21-result.json','w') as w:json.dump(out,w,indent=2);w.write('\n')
