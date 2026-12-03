from cycle import *
sys.path.append('/tmp/klin126')
from project import join

def balanced(pair,n,R):
 x=nodes(n,R);w=np.array([[[a.eval(i,j)[0] for j in x] for i in x] for a in pair]);k=n//2;f=(w[0,:,k]-w[0,k,:])/2;w-=(f[:,None]-f[None,:])[None,:,:];w-=w[:,k:k+1,k:k+1].copy();return [Poly(c,R,True) for c in w]

def comm_joins(A,B):
 out=[]
 for x in np.linspace(-.76,.76,12):
  for z in np.linspace(-.76,.76,12):
   try:y,v,w,D=join(A,B,x,z);Y,V,W,E=join(B,A,x,z);out.append((x,z,y,v,w,D,Y,V,W,E))
   except ValueError:continue
 return out

def cdef(pts):return np.array([[v[1]-V[1],w[2]-W[2]] for x,z,y,v,w,D,Y,V,W,E in pts])

def dcomm(pts,pair,n,R,u):
 a,b=unpack(u,n,R);d=[]
 for x,z,y,v,w,D,Y,V,W,E in pts:
  g=a.eval(x,y);h=b.eval(y,z);hh=b.eval(x,Y);gg=a.eval(Y,z);dy=-(g[2]+h[1])/D;dY=-(hh[2]+gg[1])/E
  d.append([g[1]+v[4]*dy-hh[1]-V[4]*dY,h[2]+w[4]*dy-gg[2]-W[4]*dY])
 return np.array(d)

def res(A):
 a,b,c=A.eval(0.,0.)[3:6];return (a+2*b+c)/(4*b)

def obs(pair,sign,n):
 s,t=cycle(pair,sign,n);v=vec(pair);print('BASE',n,np.linalg.norm(vec(t.out)-v),normdiff(pair,t.out),flush=True);print('PHYSICAL',n,res(pair[0]),res(s.out[0]),s.r,s.t,s.area,t.r,t.t,t.area,1/np.sqrt(s.area*t.area),flush=True)
 pts=comm_joins(*pair);pts1=comm_joins(*s.out);print('COMPOSITION_DEFECT',len(pts),np.max(abs(cdef(pts))),len(pts1),np.max(abs(cdef(pts1))),flush=True);comm(*pair);comm(*s.out)
 op=LinearOperator((len(v),len(v)),matvec=lambda u:t.matvec(s.matvec(u)),dtype=float);evs,vs=eigs(op,k=7,which='LM',tol=1e-9,maxiter=150)
 for e,u in zip(evs,vs.T):
  d=dcomm(pts,pair,n,.95,u.real)+1j*dcomm(pts,pair,n,.95,u.imag);d1=dcomm(pts1,s.out,n,.95,s.matvec(u.real))+1j*dcomm(pts1,s.out,n,.95,s.matvec(u.imag));print('EIG',e,np.linalg.norm(op@u.real+1j*(op@u.imag)-e*u),np.sqrt(np.mean(abs(d)**2)),np.sqrt(np.mean(abs(d1)**2)),flush=True)
 return s,t,evs,vs,pts
if __name__=='__main__':
 n=int(sys.argv[1]);pair=balanced(load(sys.argv[2],n,.95,True),n,.95);sign=1;np.savez(f'exactpair{n}.npz',c=vec(pair),sign=sign);s,t,evs,vs,pts=obs(pair,sign,n)
 if len(sys.argv)>4:
  a=balanced(load(sys.argv[3],n,.95,True),n,.95);b=balanced(load(sys.argv[4],n,.95,True),n,.95);u=(vec(a)-vec(b))/(2e-7);u/=np.linalg.norm(u);d=t.matvec(s.matvec(u));print('PHYSICAL_TANGENT',np.linalg.norm(d),np.dot(u,d),np.linalg.norm(d-np.dot(u,d)*u)/np.linalg.norm(d),np.sqrt(np.mean(dcomm(pts,pair,n,.95,u)**2)),flush=True)
  for e,w in zip(evs,vs.T):print('OVERLAP',e,abs(np.vdot(w,u)),flush=True)
