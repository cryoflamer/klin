import json,glob,sys,numpy as np
from scipy.optimize import root
from pathlib import Path
D={}
for fn in glob.glob(str(Path(sys.argv[1])/'*.out')):
 for line in open(fn):
  if line.startswith('{'):
   d=json.loads(line);D[d['n'],d['k']]=d

def step(z,k):
 p,y=z;x=np.arcsin(p);t=x+y;u=k*np.sin(t)-p;v=k*np.cos(t);a=v/np.sqrt(1-p*p)-1;b=v;c=1/np.sqrt(1-u*u);d=1/np.sqrt(1-p*p);return np.array([u,np.arcsin(u)-t]),np.array([[a,b],[c*a-d,c*b-1]])
def it(z,k,n):
 J=np.eye(2);pts=[]
 for j in range(n):pts.append(z);z,M=step(z,k);J=M@J
 return z,J,np.array(pts)
maxerr=0;bad=[];ns=[275,445,720,1165,1885,3050,4935,7985];ps=[21,34,55,89,144,233,377,610]
for (n,K),d in sorted(D.items()):
 k=float(K);p=ps[ns.index(n)];center=root(lambda z:it(z,k,5)[0]-z,[.74570416,-.64274621],tol=1e-11).x;J=it(center,k,5)[1];G=np.array([[-J[1,0],(J[0,0]-J[1,1])/2],[(J[0,0]-J[1,1])/2,J[0,1]]]);G*=np.sign(G[0,0]);C=np.linalg.cholesky(G/np.sqrt(np.linalg.det(G))).T
 for j,x in enumerate(map(float,d['roots'])):
  if n%2==0 and j==0:P=k*np.sin(x)/2;z=np.array([P,x-np.arcsin(P)])
  else:z=np.array([x,0.])
  w,_,pts=it(z,k,n);err=np.linalg.norm(w-z);maxerr=max(maxerr,err);ix=np.argmin(np.linalg.norm(pts[:5]-center,axis=1));v=(pts[ix::5]-center)@C.T;th=np.arctan2(v[:,1],v[:,0]);wn=np.sum(np.angle(np.exp(1j*(np.roll(th,-1)-th))))/(2*np.pi)
  if abs(wn+p)>1e-6:bad.append((n,K,j,wn))
print('records',len(D),'max float closure',maxerr,'bad winding',bad,'max mp closure',max(float(d['err']) for d in D.values()))
for k in ['1.49746','1.497461']:
 print('critical scaling at',k)
 for n,m in zip(ns,ns[1:]):
  if (n,k) not in D or (m,k) not in D:continue
  a,b=D[n,k],D[m,k];g=float(b['gap'])/float(a['gap']);delta=(float(b['dgap'])/float(b['gap']))/(float(a['dgap'])/float(a['gap']));print(n,m,g,delta,-np.log(g)/np.log(delta))
 for n,m in zip(ns,ns[2:]):
  if (n,k) not in D or (m,k) not in D:continue
  a,b=D[n,k],D[m,k];g=float(b['gap'])/float(a['gap']);delta=(float(b['dgap'])/float(b['gap']))/(float(a['dgap'])/float(a['gap']));print('two',n,m,g,delta,-np.log(g)/np.log(delta))
for n in [3050,4935,7985]:
 print('R at .461 .462',n,*[D[n,k]['R'][0] for k in ['1.497461','1.497462']])
 for k in ['1.49747','1.49748','1.49749','1.497495','1.4975']:
  if (n,k) not in D:continue
  d=D[n,k]; print('local',n,k,d['gap'],(float(k)-1.497461)*float(d['dgap'])/float(d['gap']))
print('versions',np.__version__)
