import numpy as np
from math import gcd,comb
T=np.longdouble

def solve(N,theta,D={},scale=1,res=None,T=np.longdouble):
 h=T(scale); phi=T(theta)/2;c=np.cos(phi);s=np.sin(phi)
 f=[np.array([.5,.5],dtype=T)];g=[f[0].copy()];A=[T(0)];B=[T(0)];fp={};gp={}
 def powers(j,seq,cache,M):
  cache[1,j]=seq[j]
  for m in range(2,M+1):
   v=np.zeros(m+2*j+1,dtype=T)
   for i in range(j+1):v+=np.convolve(seq[i],cache[m-1,j-i])
   cache[m,j]=v
 ks=np.arange(1,2*N+2,2,dtype=T);co=np.cos(ks*phi);si=np.sin(ks*phi);ct=[];st=[];fac=np.ones(N+1,dtype=T)
 for j in range(N+1):
  ct.append([co,-si,-co,si][j%4]*fac);st.append([si,co,-si,-co][j%4]*fac);fac=fac*ks*h/(2*(j+1))
 def plus(v,x,a):
  d=(len(v)-len(x))//2;v[d:d+len(x)]+=a*x
 for r in range(1,N+1):
  powers(r-1,f,fp,2*(N-r+1)+1);powers(r-1,g,gp,2*(N-r+1)+1)
  eL=np.zeros(2*r+2,dtype=T);eR=eL.copy()
  for j in range(1,r+1):
   d=r-j;hh=ct[j][:d+1];hh=np.r_[hh[::-1],hh];plus(eL,g[d],2*hh);plus(eR,f[d],2*hh)
  for a in range(1,r):
   plus(eL,fp[2*a+1,r-a],-2*s*(a+1)*A[a]);plus(eR,gp[2*a+1,r-a],-2*s*(a+1)*B[a])
  hh=fp[2*r+1,0];mid=r+1;fac=2*s*(r+1);tot=(eL[mid]+eR[mid])/(fac*hh[mid]);d=T(D.get(r,0))*h**r
  ar=tot/2+d;br=tot/2-d;A.append(ar);B.append(br);eL-=fac*ar*hh;eR-=fac*br*hh
  if res and r==N:
   p,q=res;Q=2*q//gcd(2,q);sig=(-1)**(p*Q//q);return eL[-1]+sig*eR[-1]
  area=T(0)
  for i in range(r):
   for j in range(r-i+1):
    l=r-i-j
    if j>=r:continue
    d=min(i,j)+1;area+=np.sum(ks[:d]*f[i][i+1:i+1+d]*g[j][j+1:j+1+d]*st[l][:d])*2/s
  ff=np.zeros(r+1,dtype=T);gg=ff.copy();diff=-eR[mid]/(2*c);ff[0]=(-area+diff)/2;gg[0]=(-area-diff)/2
  summ=-(eL[mid+1:]+eR[mid+1:])/(2*(co[1:r+1]-c));diff=-(eL[mid+1:]-eR[mid+1:])/(-2*(c+co[1:r+1]));ff[1:]=(summ+diff)/2;gg[1:]=(summ-diff)/2
  f.append(np.r_[ff[::-1],ff]);g.append(np.r_[gg[::-1],gg])
 return np.array(A),np.array(B)

def E(p,q,D={},T=np.longdouble):
 return solve(2*q//gcd(2,q)//2-1,2*np.arccos(T(-1))*p/q,D,res=(p,q),T=T)

if __name__=='__main__':
 print(np.__version__,np.finfo(T).nmant)
 e=E(1,7);k=E(1,7,{3:1})-e
 print('E0, k3',e,k,'check',E(1,7,{3:-2}),e+4*k,'root squared',-e/k)
 for j in [1,2,3,4,5]:print('single',j,E(1,7,{j:1}))
 for d2 in ['.1','1','10']:
  D={2:T(d2)};e0=E(1,7,D);k=E(1,7,{**D,4:1})-e0;D[4]=-e0/k
  print('d2, d4',D,'E',E(1,7,D),'even',E(3,20,D),E(5,34,D))
 d3=np.sqrt(-e/(E(1,7,{3:1})-e));D={3:d3};print('minimal late asym',D,'residual',E(1,7,D),'even',E(3,20,D),E(5,34,D),flush=True)
 tuned=D.copy()
 for p,q in [(3,20),(5,34)]:
  m=q//2-1;phi=np.arccos(T(-1))*p/q;old=E(p,q,tuned); slope=-4*np.sin(phi)*(m+1)*T(.5)**(2*m+1);tuned[m]=-old/slope
  print('tune',p,q,tuned[m],E(p,q,tuned),flush=True)
 print('recheck',*[E(p,q,tuned) for p,q in [(1,7),(3,20),(5,34)]],flush=True)
 theta=2*np.arctan(T('.5'));h=T('.01');N=80
 for label,prof in [('symmetric',{}),('d3',D),('tuned',tuned)]:
  a,b=solve(N,theta,prof,h); print(label,flush=True)
  for r in [10,20,30,40,50,60,70,80]: print(r,float(np.log10(max(abs(a[r]),abs(b[r])))-r*np.log10(h)),float(a[r]/a[r-1]/h),flush=True)
