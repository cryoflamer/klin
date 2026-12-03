from roots import *
k=1.477985821294993
cases=[(17,2,-.8763629719565631794),(17,2,-.8885921882197051196),(72,1,1.4881119603727862216),(72,2,-.8764784658627016874),(305,2,-.8764691562087190477),(305,2,-.8883670899592195808),(1292,1,1.4881431642921191787),(1292,2,-.8764697343271518420)]
e=0.;hm=1.;fm=2.;count=0
for q,kind,x in cases:
 z,_=initial(x,k,kind)
 for j in range(5*q):
  p,y=z;t=np.arcsin(p)+y;Q=np.sqrt(1-p*p);V=np.array([-np.cos(t),-np.sin(t)]);N=np.array([-V[1],V[0]]);w=np.array([-k,0.])+p*N-Q*V;h=1-w@w;B=w@V;L=-B+np.sqrt(B*B+h)
  assert h>0 and 0<L<2*Q
  normal=w+L*V;v=V-2*(V@normal)*normal;v[0]*=-1;normal[0]*=-1;u=normal@np.array([-v[1],v[0]]);zz,_=step(z,k);t1=np.arcsin(zz[0])+zz[1];v1=np.array([-np.cos(t1),-np.sin(t1)]);e=max(e,abs(u-zz[0]),np.max(abs(v-v1)));hm=min(hm,h);fm=min(fm,L,2*Q-L);z=zz;count+=1
print(count,hm,fm,e)
