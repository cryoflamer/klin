import sys,hashlib,json
from pathlib import Path
from cycle import Step,unpack,vec,np
src,dst=sys.argv[1:3]
a=np.load(src,allow_pickle=False);c=a['c'];R=float(a['R']);sg=int(a['sign']);n=int(np.sqrt(c.size/2))-1
assert c.shape==(2*(n+1)**2,) and np.isfinite(c).all()
s=Step(unpack(c,n,R),3,sg,n,R)
w=vec(s.out);v=s.out[0].eval(0,0)[3:6];res=(v[0]+2*v[1]+v[2])/(4*v[1]);asym=np.max(abs(s.raw-s.raw[:,::-1,::-1].transpose(0,2,1)),axis=(1,2))
from iterate import Chain
C=Chain(*s.pair,3);err=max(np.max(abs(C.obs(z)[1])) for z in s.coords.reshape(-1,5))
with open(dst,'xb') as f:np.savez(f,c=w,sign=-sg,R=R)
b=Path(dst).read_bytes();print(json.dumps(dict(input_sha256=hashlib.sha256(Path(src).read_bytes()).hexdigest(),sha256=hashlib.sha256(b).hexdigest(),bytes=len(b),shape=list(w.shape),norm=float(np.linalg.norm(w)),sign=-sg,R=R,n=n,area=s.area,residue=res,asym=asym.tolist(),extent=float(np.max(abs(s.coords))),max_force=err,anchor=s.z.tolist(),diagonal_force=float(s.v[1]+s.v[2]))))
