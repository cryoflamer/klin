from probe import *
from math import gcd
k=1.497;kind=1
seeds=[(25,2,[.74688939,-.64389185],[.74506825,-.63436414]),(40,3,[.74697417,-.66343457],[.74780458,-.63185475]),(65,5,[.74885467,-.64260007],[.74821493,-.63825962]),(105,8,[.74911762,-.64213116],[.747649,-.63267098]),(170,13,[.749027,-.64229947],[.74925278,-.64385874])]
def info(z,n):
 w,J=it(z,k,n,kind);o=orbit(z,k,n,kind);return J,o,np.linalg.norm(w-z),min(np.linalg.norm(o[1:]-z,axis=1)),max(abs(o[:,0]))
def winding(o,center,C):
 v=(o-center)@C.T;theta=np.arctan2(v[:,1],v[:,0]);return sum(np.angle(np.exp(1j*(np.roll(theta,-1)-theta))))/(2*np.pi)
def measure(z,J,n,v,N=16384):
 C=chart(J);pts=samples(z+v,k,n,kind,N);assert len(pts)==N;xy=(pts-z)@C.T;th=np.arctan2(xy[:,1],xy[:,0]);ix=np.argsort(th);xy=xy[ix];A=abs(np.sum(xy[:,0]*np.roll(xy[:,1],-1)-xy[:,1]*np.roll(xy[:,0],-1)))/2;gap=max(np.diff(np.r_[th[ix],th[ix][0]+2*np.pi]));return A,gap,pts

def action(o):
 q=np.arcsin(o[:,0])+o[:,1];return sum(2*(1-np.cos((q+np.roll(q,-1))/2))-k*(1-np.cos(q)))
if __name__=='__main__':
 parent,Jp=solve(np.array([.74769411,-.64774621]),k,5,kind);Cp=chart(Jp);print('parent',parent, np.trace(Jp),flush=True)
 for n,p,se,sh in seeds+[(240,1,[.7467141,-.66349633],[.74738335,-.66254769])]:
  z,J=solve(np.array(se),k,n,kind);h,H=solve(np.array(sh),k,n,kind);assert z is not None and h is not None
  J,o,res,sep,maxp=info(z,n);H,oh,rh,seph,maxph=info(h,n);assert sep>1e-7 and seph>1e-7 and np.trace(J)<2 and np.trace(J)>-2 and np.trace(H)>2
  base=5 if n!=240 else 40;center=parent if base==5 else solve(np.array(seeds[1][2]),k,40,kind)[0];C=Cp if base==5 else chart(it(center,k,40,kind)[1]);print('chain',n,'z',repr(z),'h',repr(h),'tr',np.trace(J),np.trace(H),'res',res,rh,'primitive sep',sep,seph,'maxp',maxp,maxph,'wind',winding(o[::base],center,C),winding(oh[::base],center,C),'action diff',action(o)-action(oh),flush=True)
  C=chart(J);hs=oh[np.argmin(np.linalg.norm((oh-z)@C.T,axis=1))];v=hs-z;print('saddle sep',np.linalg.norm(C@v),flush=True)
  for f in [.02,.05,.1]:
   A,g,pts=measure(z,J,n,f*v);Ah,_,_=measure(z,J,n,f*v,8192);print('area',f,A,'gap',g,'half',abs(A-Ah)/A,flush=True)
 z,J=solve(np.array(seeds[1][2]),k,40,kind);C=chart(J);child,_=solve(np.array([.7467141,-.66349633]),k,240,kind);childpts=orbit(child,k,240,kind)[::40]
 for r in [.00045,.0005,.00055,.0006]:
  v=np.linalg.solve(C,[r,0]);A,g,pts=measure(z,J,40,v);xy=(pts-z)@C.T;theta=np.arctan2(xy[:,1],xy[:,0]);order=np.argsort(theta);rt=np.linalg.norm(xy[order],axis=1);angles=theta[order];ch=(childpts-z)@C.T;ca=np.arctan2(ch[:,1],ch[:,0]);rbound=np.interp(ca,angles,rt,period=2*np.pi);print('enclose',r,A,g,'child max relative radius',max(np.linalg.norm(ch,axis=1)/rbound),'spread',max(rt)/min(rt),'freq',freq(z+v,z,C,k,40,kind,16384),flush=True)
 print(np.__version__,scipy.__version__ if 'scipy' in globals() else __import__('scipy').__version__,__import__('numba').__version__)
