from audit import *
p,s,R=loadseed('/tmp/klin138/root3_48.npz',56);C=Cycle(p,3,3,s,56,R)
for k,a in enumerate(C.pairs[:-1]):
 pts=pts_at(a,13,.8);js=joins(a,pts);dd=cdef(js).reshape(-1,2);ind=np.argsort(np.max(abs(dd),axis=1))[-5:]
 for i in ind:
  x,z,y,v,w,D,Y,V,W,E=js[i];print('POINT',k,x,z,y,Y,dd[i],D,E,flush=True)
  if max(abs(dd[i]))<.001:continue
  for A,B in [a,a[::-1]]:
   grid=np.linspace(-R,R,1001);f=lambda t:A.eval(x,t)[2]+B.eval(t,z)[1];fs=[f(t) for t in grid];roots=[]
   for lo,hi,flo,fhi in zip(grid[:-1],grid[1:],fs[:-1],fs[1:]):
    if flo*fhi<0:
     t=brentq(f,lo,hi);v=A.eval(x,t);w=B.eval(t,z);roots.append((t,v[5]+w[3],v[4],w[4],v[1],w[2]))
   print('ROOTS',roots,flush=True)
