import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'84'))
from transmit import *
from geometry import geom

def hermites(q,n):
 B=np.empty((len(q),n)); B[:,0]=np.pi**(-.25)*np.exp(-q*q/2); B[:,1]=np.sqrt(2)*q*B[:,0]
 for j in range(2,n):B[:,j]=np.sqrt(2/j)*q*B[:,j-1]-np.sqrt((j-1)/j)*B[:,j-2]
 return B

def run(args,N,L,nf,order,ratios):
 k,ci,co,phi,src,dsts,w=geom(args,order)
 x,v,ft,it=grid(N,L);dx=x[1]-x[0];rev=(-np.arange(N))%N
 def tail(W):return max(np.sum(abs(W[abs(x)>.85*L])**2,axis=0).max(),np.sum(abs(ft(W)[abs(v)>.85*max(abs(v))])**2,axis=0).max())
 def switch(W,l,c,inv=False):
  C=c*l*l; newl=np.hypot(1/l,c*l); newc=-C/(newl*newl); th=np.arctan2(1.,C)
  if th>np.pi/2:W=W[rev];th-=np.pi
  a=np.tan(th/2); b=np.sin(th); K=np.exp(-.5j*a*x*x)[:,None]
  W=K*it(np.exp(-.5j*b*v*v)[:,None]*ft(K*W))
  if inv:W=W[rev]
  return W,newl,newc
 nodes,weights=leggauss(16);nodes=(nodes+1)/2;weights/=2
 for r in ratios:
  h=r*phi/(2*np.pi);ai,bi,li=frame(src,w,h,nf);ei,Vi=eigh(ai);si=ei>1e-10;ei=ei[si];Vi=Vi[:,si]
  l=li;ch=-bi[1];b=bi.copy();b[1]=0
  W=hermites(x,nf)@Vi*np.sqrt(dx)*np.exp(-1j*polyval(l*x,polyint(b)))[:,None];gram=np.max(abs(W.conj().T@W-np.eye(len(ei))));edge=tail(W);zz=ci.copy();sh=np.sqrt(h); widths=[l]
  for j in range(5):
   W=W[rev];P0,t=-zz;d=sh*l*x
   odd=np.sin(d)-d;even=2*np.sin(d/2)**2-d*d/2
   m=abs(d)<.03;odd[m]=d[m]**3*(-1/6+d[m]**2*(1/120-d[m]**2/5040));even[m]=d[m]**4*(-1/24+d[m]**2*(1/720-d[m]**2/40320))
   R=k*(np.cos(t)*even+np.sin(t)*odd)/h
   W*=np.exp(1j*R)[:,None];ch+=k*np.cos(t);edge=max(edge,tail(W));P0-=k*np.sin(t)
   W,l,ch=switch(W,l,ch,True);widths.append(l);edge=max(edge,tail(W));d=sh*l*x;arg=P0+nodes[:,None]*d
   if np.max(abs(arg))>=1:raise ValueError('chart')
   R=d**3/h*np.sum(weights[:,None]*(1-nodes[:,None])**2*arg/(1-arg*arg)**1.5,axis=0)
   W*=np.exp(1j*R)[:,None];ch+=2/np.sqrt(1-P0*P0);edge=max(edge,tail(W));zz=np.array([P0,t+2*np.arcsin(P0)]);W,l,ch=switch(W,l,ch);widths.append(l);edge=max(edge,tail(W))
  for name,dst in zip(['out','inside','far'],dsts):
   ao,bo,lo=frame(dst,w,h,nf);eo,Vo=eigh(ao);so=eo>1e-10;eo=eo[so];Vo=Vo[:,so]
   b=bo.copy();b[1]+=ch
   O=hermites(l*x/lo,nf)@Vo*np.sqrt(dx*l/lo)*np.exp(-1j*polyval(l*x,polyint(b)))[:,None]
   og=np.max(abs(O.conj().T@O-np.eye(len(eo))));C=O.conj().T@W;T=np.sqrt(eo[:,None])*C*np.sqrt(ei);s=svdvals(T)**2
   print('RESULT',args[0],r,name,'mix',s.sum()/ei.sum(),'s1',s[0],'trace',ei.sum(),eo.sum(),'gram',gram,og,'tail',edge,tail(O),'closure',np.linalg.norm(zz-co),flush=True)
if __name__=='__main__':
 n=int(sys.argv[1]);run(next(a for a in DATA if a[0]==n),int(sys.argv[2]),float(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5]),list(map(float,sys.argv[6:])) or [.3,1,3,10])
