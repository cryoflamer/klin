from code016 import *
# continuation toward the elementary roots, not simply extending tails
for n,h,J0,ja,jb,ta,tb,prev in [(17,4,471,376,384,'-2.288e-8','-1.608e-8',['-2.2798390744358567e-8','-1.6173237229749185e-8']),(305,72,6934,5526,5678,'-2.212e-9','-1.461e-9',['-2.206321288543177e-9','-1.469243932977839e-9'])]:
 if n!=int(sys.argv[1]):continue
 s,mu,v,orb=setup(n);lim=[root(s,v,ja,2,ta),root(s,v,jb,1,tb)];prev=list(map(m.mpf,prev))
 # use corrected area of the elementary pair from code016 output
 A=m.mpf('0.0000002312309477907159336568992' if n==17 else '4.198503121963035841416393e-11');target=2*A
 last=None
 for M in range(3,7):
  J=J0+M*n;ts=[];seqs=[];dets=[];margins=[];centerd=[]
  for t0,t1 in zip(lim,prev):
   guess=t0+(t1-t0)/mu**2;off=abs(guess-t0)/5
   t=m.findroot(lambda t:g(path(s,v,t,J,1,False),1),(guess-off,guess+off),tol=m.mpf('1e-50'))
   assert min(t0,t1)<t<max(t0,t1)
   seq=path(s,v,t,J,1);assert abs(g(seq[-1],1))<m.mpf('1e-46')
   u=v.copy()
   for z,Z in zip(seq,seq[1:]):
    a=K*(1+z[0]);d=m.sqrt(1+2*Z[1]);u=m.matrix([[2*a/d-1,-2/d],[a,-1]])*u;u/=m.norm(u)
   q,p=seq[-1];w=m.matrix([[1,0],[K*(1+q),-1]])*u;D=(u[0]*w[1]-u[1]*w[0])/m.norm(w)
   arr=np.array(seq+[R(z,1) for z in seq[-2::-1]],dtype=float);margin=float(min(phy(*arr.T,k)));assert margin>0
   iend=(n-1)//2;dc=m.norm(m.matrix(seq[-1])-m.matrix(orb[iend]));centerd.append(dc)
   ts.append(t);seqs.append(seq);dets.append(D);margins.append(margin)
  a,b=seqs;S=2*(chord(a[0],b[0])+action(b)-action(a))-K*(Phi(b[-1][0])-Phi(a[-1][0]));err=target-S
  print('M',n,M,'area',ss(S),'relative gap',ss(err/target),'gap ratio',ss(last/err) if last is not None else '-', 'seed',list(map(ss,ts)),'distance to middle phase',list(map(ss,centerd)),'det',list(map(ss,dets)),'margin',min(margins),flush=True)
  prev=ts;last=err
