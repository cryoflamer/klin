"""Resume the exact 163 proposal on fixed grids; metrics and acceptance as in 158."""
import sys,json
import numpy as np
from cycle import Step, unpack, vec
from phase import evalpts

def model(V, sign, R):
    n=int(np.sqrt(V.shape[1]/2))-1
    ref=np.tile((-1.)**(np.arange(n+1)[:,None]+np.arange(n+1)),(2,1)).ravel()
    p=[unpack(v,n,R) for v in V]; S=[Step(a,3,sign*(-1)**i,n,R) for i,a in enumerate(p)]
    A=Step(S[0].out,3,-sign,n,R); B=Step(A.out,3,sign,n,R); M=Step(S[1].out,3,sign,n,R)
    f=np.array([vec(S[2].out)*ref-V[0],vec(S[0].out)-V[1],vec(S[1].out)-V[2]])
    h=np.array([f[0],(vec(B.out)-vec(M.out))*ref,(vec(M.out)-vec(S[2].out))*ref]); d=vec(B.out)*ref-V[0]
    return p,S,A,B,M,f,h,d

def direct(z):return [z[0][0],z[1][0].out,z[2].out]
def metrics(z,grids,weight=100.):
    values=[]
    for i,grid in enumerate(grids):
        pairs=z[0] if i%2==0 else direct(z)
        values.append(np.concatenate([evalpts(a,b)[0] for a,b in zip(pairs,grid)]))
    g,gd,cg,cd,vg,vd=values;f,h,d=z[5:]
    return np.array([np.linalg.norm(np.r_[f.ravel(),h.ravel(),d,weight*g,3*weight*gd]),np.linalg.norm(gd),np.linalg.norm(f),np.linalg.norm(h),np.linalg.norm(d),*[np.max(abs(x)) for x in (cg,cd,vg,vd)],np.linalg.norm(g)])

def main():
    a=np.load(sys.argv[1],allow_pickle=False);p=np.load(sys.argv[2],allow_pickle=False)
    V=a['V'];sg=int(a['sign']);R=float(a['R']);w=float(p['weight']);base=a['base'];grids=[[a[f'grid{i}_{j}'] for j in range(3)] for i in range(6)]
    mode=sys.argv[3]
    if mode=='base':
        m=metrics(model(V,sg,R),grids,w);print('BASE',json.dumps(m.tolist()),flush=True);np.testing.assert_allclose(m,base,rtol=1e-10,atol=1e-12);return
    fac=float(mode); W=V+fac*p['dv']+fac**2*p['acc']
    try:
        z=model(W,sg,R);new=metrics(z,grids,w)
    except (ValueError,RuntimeError) as e:
        print('REJECT',fac,repr(e),flush=True);return
    ok=bool(np.all(new[:5]<base[:5]) and np.all(new[5:9]<=base[5:9]))
    print('TRY',fac,json.dumps(new.tolist()),'ACCEPT',ok,flush=True)
    if ok:
        with open(f'accepted-{fac}.npz','xb') as f:np.savez_compressed(f,c=W,sign=sg,R=R,fac=fac,metrics=new)
if __name__=='__main__':main()
