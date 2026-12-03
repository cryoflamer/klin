import sys
from pathlib import Path
sys.path[:0]=[str(Path(__file__).resolve().parent.parent/'129'),'/tmp/klin129','/tmp/klin126']
from physical import *
from scipy.linalg import lstsq

def pts_at(A,B,N,span):
 out=[]
 for x in np.linspace(-span,span,N):
  for z in np.linspace(-span,span,N):
   try:y,v,w,D=join(A,B,x,z);Y,V,W,E=join(B,A,x,z);out.append((x,z,y,v,w,D,Y,V,W,E))
   except ValueError:continue
 return out

def reevaluate(pair,pts):
 A,B=pair;out=[]
 for x,z,*_ in pts:
  y,v,w,D=join(A,B,x,z);Y,V,W,E=join(B,A,x,z);out.append((x,z,y,v,w,D,Y,V,W,E))
 return cdef(out).ravel()

def krylov(s,t,f,pts,pts1,k,n):
 Q=[];F=[];C=[];u=f/np.linalg.norm(f)
 for j in range(k):
  Q.append(u);p=s.matvec(u);w=t.matvec(p);F.append(u-w);C.append(np.r_[dcomm(pts,s.pair,n,.95,u).ravel(),dcomm(pts1,s.out,n,.95,p).ravel()]);q=np.array(Q)
  for _ in range(2):w-=q.T@(q@w)
  v=np.linalg.norm(w)
  if v<1e-13:break
  u=w/v
 return np.array(Q).T,np.array(F).T,np.array(C).T

def run(n,seed,k,weight,iters):
 a=np.load(seed);v=a['c'];sign=int(a['sign']);pair=unpack(v,n,.95)
 s,t=cycle(pair,sign,n)
 # fixed endpoint training and holdout sets, no moving goalposts
 pts=pts_at(*pair,13,.8);pts1=pts_at(*s.out,13,.8);hold=pts_at(*pair,12,.76);hold1=pts_at(*s.out,12,.76)
 def metrics(pair,s,t):
  f=vec(t.out)-vec(pair);c=np.r_[reevaluate(pair,pts),reevaluate(s.out,pts1)];h=np.r_[reevaluate(pair,hold),reevaluate(s.out,hold1)];return f,c,h
 f,c,h=metrics(pair,s,t);print('COUNTS',len(pts),len(pts1),len(hold),len(hold1),flush=True)
 def report(i,pair,s,t,f,c,h):
  print('STATE',i,np.linalg.norm(f),np.max(abs(c)),np.max(abs(h)),res(pair[0]),res(s.out[0]),1/np.sqrt(s.area*t.area),flush=True)
 report(0,pair,s,t,f,c,h)
 for it in range(iters):
  pp=pts_at(*pair,13,.8);pp1=pts_at(*s.out,13,.8)
  if [(a[0],a[1]) for a in pp]!=[(a[0],a[1]) for a in pts] or [(a[0],a[1]) for a in pp1]!=[(a[0],a[1]) for a in pts1]:print('TRAIN CHANGED');break
  Q,F,C=krylov(s,t,f,pp,pp1,k,n);print('KRYLOV',Q.shape[1],np.linalg.norm(F),np.linalg.norm(C),flush=True)
  # penalized linearized constrained least squares, with small trust regularization
  N=Q.shape[1];d=lstsq(np.vstack([F,weight*C,1e-3*np.eye(N)]),np.r_[f,-weight*c,np.zeros(N)],cond=1e-12)[0];dv=Q@d
  print('LINEAR',np.linalg.norm(dv),np.linalg.norm(F@d-f),np.max(abs(c+C@d)),flush=True)
  old=np.linalg.norm(np.r_[f,weight*c]);accepted=False
  for fac in [1,.5,.25,.125,.0625,.03125]:
   try:
    new=unpack(v+fac*dv,n,.95);ss,tt=cycle(new,sign,n);ff,cc,hh=metrics(new,ss,tt);score=np.linalg.norm(np.r_[ff,weight*cc]);print('TRY',fac,score,np.linalg.norm(ff),np.max(abs(cc)),np.max(abs(hh)),flush=True)
    if score<old and np.linalg.norm(ff)<np.linalg.norm(f):accepted=True;break
   except Exception as e:print('REJECT',fac,repr(e),flush=True)
  if not accepted:break
  pair,s,t,f,c,h=new,ss,tt,ff,cc,hh;v=vec(pair);report(it+1,pair,s,t,f,c,h);np.savez(f'constrained{n}_{weight}.npz',c=v,sign=sign)
 print('OFFGRID',normdiff(pair,t.out),flush=True);comm(*pair);comm(*s.out)
if __name__=='__main__':run(int(sys.argv[1]),sys.argv[2],int(sys.argv[3]),float(sys.argv[4]),int(sys.argv[5]))
