from audit import *
p,s,R=loadseed(sys.argv[1],int(sys.argv[2]));x,z=.8,-.8
for A,B in [p,p[::-1]]:
 y,v,w,D=join(A,B,x,z);mom=-v[1];print('AB',y,mom,w[2],flush=True)
 def allforward(A,x,p):
  grid=np.linspace(-R,R,1001);vals=np.array([A.eval(x,z) for z in grid]);fs=vals[:,1]+p;roots=[]
  for a,b,fa,fb in zip(grid[:-1],grid[1:],fs[:-1],fs[1:]):
   if fa*fb<0:
    z=brentq(lambda z:A.eval(x,z)[1]+p,a,b);v=A.eval(x,z);roots.append((z,v[2],v[4]))
  print('FORWARD',x,p,'range',fs.min(),fs.max(),'mixed max',vals[:,4].max(),'roots',roots,flush=True);return roots
 for Y,P,b in allforward(B,x,mom):allforward(A,Y,P)
