from cycle import *

def refine(pair,sign,n,steps):
 R=pair[0].R;v=vec(pair);s,t=cycle(pair,sign,n);f=vec(t.out)-v;print('BASE',n,np.linalg.norm(f),normdiff(pair,t.out),flush=True)
 for it in range(steps):
  op=LinearOperator((len(v),len(v)),matvec=lambda u:u-t.matvec(s.matvec(u)),dtype=float);count=[0]
  def cb(r):count[0]+=1
  dv,info=gmres(op,f,rtol=1e-8,atol=1e-12,restart=40,maxiter=3,callback=cb,callback_type='pr_norm');print('GMRES',it,info,count,np.linalg.norm(dv),flush=True)
  for fac in [1,.5,.25,.125,.0625]:
   try:
    new=unpack(v+fac*dv,n,R);ss,tt=cycle(new,sign,n);ff=vec(tt.out)-vec(new);print('TRY',fac,np.linalg.norm(ff),flush=True)
    if np.linalg.norm(ff)<np.linalg.norm(f):break
   except Exception as e:print('REJECT',repr(e),flush=True)
  else:break
  pair=new;v=vec(pair);s,t=ss,tt;f=ff;print('NEWTON',n,it+1,np.linalg.norm(f),normdiff(pair,t.out),s.r,s.t,s.area,t.r,t.t,t.area,flush=True);np.savez(f'final{n}.npz',c=v,sign=sign)
  if np.linalg.norm(f)<1e-10:break
 def residue(A):
  a,b,c=A.eval(0.,0.)[3:6];return (a+2*b+c)/(4*b)
 print('RES',n,residue(pair[0]),residue(s.out[0]),'Lambda',1/np.sqrt(s.area*t.area),flush=True);comm(*pair);comm(*s.out)
 op=LinearOperator((len(v),len(v)),matvec=lambda u:t.matvec(s.matvec(u)),dtype=float);evs,vs=eigs(op,k=7,which='LM',tol=1e-9,maxiter=150);print('EIGS',evs,flush=True);print('EIGRES',[np.linalg.norm(op@u.real+1j*(op@u.imag)-e*u)/np.linalg.norm(u) for e,u in zip(evs,vs.T)],flush=True)
 return pair,sign
if __name__=='__main__':
 n=int(sys.argv[1]);p=np.load(sys.argv[2]);old=int(np.sqrt(len(p['c'])/2))-1;v=p['c'].reshape(2,old+1,old+1);w=np.zeros((2,n+1,n+1));k=min(n,old)+1;w[:,:k,:k]=v[:,:k,:k];refine(unpack(w.ravel(),n,.95),int(p['sign']),n,int(sys.argv[3]))
