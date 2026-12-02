import numpy as np
from math import comb,gcd

def amplitude(p,q,T=np.longdouble):
 Q=2*q//gcd(2,q); N=Q//2-1; phi=np.arccos(T(-1))*p/q;c=np.cos(phi);s=np.sin(phi);R=-2*(1-(8+np.sqrt(T(201)))/16)/3
 f=[np.array([.5,.5],dtype=T)];g=[f[0].copy()];A=[T(0)];fp={};gp={}
 def powers(j,seq,cache,M):
  cache[1,j]=seq[j]
  for m in range(2,M+1):
   v=np.zeros(m+2*j+1,dtype=T)
   for i in range(j+1):v+=np.convolve(seq[i],cache[m-1,j-i])
   cache[m,j]=v
 ks=np.arange(1,2*N+2,2,dtype=T);co=np.cos(ks*phi);si=np.sin(ks*phi);ct=[];st=[];fac=np.ones(N+1,dtype=T)
 for j in range(N+1):
  ct.append([co,-si,-co,si][j%4]*fac);st.append([si,co,-si,-co][j%4]*fac);fac=fac*ks/(2*(j+1))
 def plus(v,x,a):
  d=(len(v)-len(x))//2;v[d:d+len(x)]+=a*x
 for r in range(1,N+1):
  powers(r-1,f,fp,2*(N-r+1)+1);powers(r-1,g,gp,3)
  eL=np.zeros(2*r+2,dtype=T);eR=eL.copy()
  for j in range(1,r+1):
   d=r-j;h=ct[j][:d+1];h=np.r_[h[::-1],h];plus(eL,g[d],2*h);plus(eR,f[d],2*h)
  for a in range(1,r):plus(eL,fp[2*a+1,r-a],-2*s*(a+1)*A[a])
  plus(eR,gp[3,r-1],-4*s*R)
  h=fp[2*r+1,0];mid=r+1;ar=(eL[mid]+eR[mid])/(2*s*(r+1)*h[mid]);A.append(ar);eL-=2*s*(r+1)*ar*h
  if r==N:
   sig=(-1)**(p*Q//q);E=eL[-1]+sig*eR[-1];v=2**(N+1)*E/(Q*s);M=T(comb(4*N+2,2*N+1))/T(4)**(2*N+1);D=-(N+1)*E**2/(Q**2*s**2*M);return E,v,D
  area=T(0)
  for i in range(r):
   for j in range(r-i+1):
    l=r-i-j
    if j>=r:continue
    d=min(i,j)+1;area+=np.sum(ks[:d]*f[i][i+1:i+1+d]*g[j][j+1:j+1+d]*st[l][:d])*2/s
  ff=np.zeros(r+1,dtype=T);gg=ff.copy();diff=-eR[mid]/(2*c);ff[0]=(-area+diff)/2;gg[0]=(-area-diff)/2
  summ=-(eL[mid+1:]+eR[mid+1:])/(2*(co[1:r+1]-c));diff=-(eL[mid+1:]-eR[mid+1:])/(-2*(c+co[1:r+1]));ff[1:]=(summ+diff)/2;gg[1:]=(summ-diff)/2
  f.append(np.r_[ff[::-1],ff]);g.append(np.r_[gg[::-1],gg])
if __name__=='__main__':
 for p,q in [(1,7),(3,20),(5,34),(9,61),(31,210)]:
  a=amplitude(p,q);b=amplitude(p,q,np.float64);print(p,q,a,b,flush=True)
