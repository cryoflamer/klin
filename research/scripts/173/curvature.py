import numpy as np
from scipy.linalg import solve_banded
from finite import orbit,K,tw
from cross import solve
from scipy.optimize import brentq

PAIRS=[(72,1292),(305,5473),(1292,23184)]
BASE=[.804725164419154,.8047254600330985,.8047254451044544]

def jet(o,k,c,d):
 p,q,U=o;n=q//2-int(q%2==0);t=tw*(np.arange(q)*p%q/q+U)
 sn,cs=np.sin(t),np.cos(t);s2,c2=np.sin(2*t),np.cos(2*t)
 ab=np.ones((3,n));ab[1]=-2-k*cs[1:n+1];ab[1,-1]-=q%2
 def extend(z):return np.r_[0,z,[] if q%2 else [0],-z[::-1]]
 def inv(rhs):return extend(solve_banded((1,1),ab,rhs[1:n+1]))
 def H(z):return np.roll(z,1)-2*z+np.roll(z,-1)-k*cs*z
 f=(c*sn+d*s2/2)/tw;u=inv(f)
 g=-k*tw*sn*u*u+2*(c*cs+d*c2)*u;w=inv(g)
 v=k*cs;v1=c*cs+d*c2-k*tw*sn*u
 v2=-k*tw*tw*cs*u*u-k*tw*sn*w-2*tw*(c*sn+2*d*s2)*u
 J=np.eye(2,dtype=np.longdouble);D=np.zeros_like(J);E=np.zeros_like(J)
 for b,b1,b2 in zip(v.astype(np.longdouble),v1.astype(np.longdouble),v2.astype(np.longdouble)):
  M=np.array([[1+b,1],[b,1]],dtype=np.longdouble);N=np.array([[b1,0],[b1,0]],dtype=np.longdouble);L=np.array([[b2,0],[b2,0]],dtype=np.longdouble)
  J,D,E=M@J,M@D+N@J,M@E+2*N@D+L@J
 return np.array([(2-np.trace(J))/4,-np.trace(D)/4,-np.trace(E)/4],float),max(abs(H(u)-f)),max(abs(H(w)-g))

def main():
 old=None;p,q,pp,qq=1,4,0,1;seeds={}
 while q<=23184:
  old,_=orbit(p,q,old);seeds[q]=old;p,q,pp,qq=4*p+pp,4*q+qq,p,q
 for (q,Q),k in zip(PAIRS,BASE):
  os=[solve(seeds[i],k,0)[0] for i in (q,Q)]
  def diff(c,d):
   x,y=[jet(o,k,c,d) for o in os];return y[0]-x[0],max(x[1],y[1]),max(x[2],y[2])
  Fk=diff(1,0)[0][1];Fa=diff(0,1)[0][1];C=-Fa/Fk
  v,e1,e2=diff(C,1);B=-v[2]/(2*Fk)
  print('JET',q,Q,'K',k,'F',v[0],'Fk',Fk,'Fa',Fa,'C',C,'B',B,'directional_second',v[2],'residuals',e1,e2,flush=True)
  for a in [1e-4,1e-3,-1e-3]:
   kk=k+C*a+B*a*a
   def f(kk):return solve(os[1],kk,a)[1]-solve(os[0],kk,a)[1]
   try:print('PREDICT',q,Q,a,kk,'F',f(kk),'Flinear',f(k+C*a),flush=True)
   except ValueError as ex:print('FAIL',q,Q,a,ex,flush=True)
  for h in [1e-5,1e-4]:
   try:
    f=lambda a:solve(os[1],k+C*a,a)[1]-solve(os[0],k+C*a,a)[1]
    val=(f(h)+f(-h)-2*f(0))/h**2
    print('FD',q,Q,h,val,'relative',abs(val-v[2])/abs(v[2]),flush=True)
   except ValueError as ex:print('FAIL FD',ex,flush=True)
if __name__=='__main__':main()
