import numpy as np
J=np.array([[0.,-1.],[1.,0.]])
max_ref=max_twist=max_inv=max_L=0.; n=0
for rho in [.1,.5,1.,2.,10.]:
 for phi in np.linspace(-2.,2.,9):
  for t in np.linspace(-.95,.95,21):
   P=np.array([np.cos(phi),np.sin(phi)])
   v=np.sqrt(1-t*t)*P+t*(J@P)
   C=P+rho*(J@v)
   w=v-2*np.dot(v,P)*P
   Cp=P+rho*(J@w)
   max_ref=max(max_ref,np.linalg.norm(Cp-(2*np.dot(C,P)*P-C)))
   r2=np.dot(C,C); r=np.sqrt(r2)
   max_inv=max(max_inv,abs(np.dot(Cp,Cp)-r2),abs((1+rho*rho-r2)/(2*rho)-t))
   # next crossing: other intersection of unit circle and orbit circle
   e=Cp/np.linalg.norm(Cp); aa=(1+r2-rho*rho)/(2*r); bb=np.sqrt(1-aa*aa)
   pts=[aa*e+bb*J@e,aa*e-bb*J@e]
   Q=max(pts,key=lambda z:np.linalg.norm(z-P))
   vn=J@(Q-Cp)/rho
   assert np.dot(vn,Q)>0
   delta=np.arctan2(rho*np.sqrt(1-t*t),1-rho*t)
   pred=np.array([np.cos(phi-2*delta),np.sin(phi-2*delta)])
   max_twist=max(max_twist,np.linalg.norm(Q-pred))
   # canonical angular momentum at intermediate flight point
   ang=.37*((np.arctan2(*(Q-Cp)[::-1])-np.arctan2(*(P-Cp)[::-1]))%(2*np.pi))
   a=P-Cp; X=Cp+np.cos(ang)*a+np.sin(ang)*J@a; V=J@(X-Cp)/rho
   L=X[0]*V[1]-X[1]*V[0]-np.dot(X,X)/(2*rho)
   max_L=max(max_L,abs(L-(rho*rho-r2)/(2*rho)))
   n+=1
print(np.__version__,n,max_ref,max_twist,max_inv,max_L)
