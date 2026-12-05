import numpy as np, json, sys
import bridge007 as b, comp008 as c

def check(q,s,l,k,N,prev=None):
    R,D,sn,p,e=c.setup(q,l,k,s,N)
    if np.max(abs(R))>1e-10: raise ValueError('residual')
    z=(q[:-1]+q[1:])/2; zz=np.r_[z,(sn+np.roll(sn,-1))/2]; lo=min(0.,min(zz)); hi=max(0.,max(zz)); crit=[lo,hi]
    if l<.5:
        a=np.arcsin(l/(1-l))
        for m in range(int(np.floor(lo/(2*np.pi)))-1,int(np.ceil(hi/(2*np.pi)))+2):
            crit.extend(x for x in [a+2*np.pi*m,np.pi-a+2*np.pi*m] if lo<x<hi)
    margin=float(min(b.df(np.array(crit),l)))
    if margin<.001: raise ValueError('inverse margin')
    d0=abs(q[0]-sn[0])*np.linalg.norm(e[0][1]); d1=abs(q[-1]-sn[4])*np.linalg.norm(e[1][1])
    if max(d0,d1)>1e-5 or min(d0,d1)<1e-14: raise ValueError('tail distance')
    if D<.02: raise ValueError('signed determinant')
    if prev is not None and max(abs(q-prev))>.10: raise ValueError('segment jump')
    if min(np.linalg.norm(np.c_[sn,p]-np.roll(np.c_[sn,p],j,axis=0),axis=1).min() for j in range(1,5))<1e-4: raise ValueError('period separation')
    return dict(l=float(l),k=float(k),q=float(q[N]),p=float(b.f(z[N-1],l)),D=float(D),mu=float(e[0][0]),margin=margin,resid=float(max(abs(R))),tail0=float(d0),tail1=float(d1),minmid=float(min(zz)),maxmid=float(max(zz))),sn

def step(q,s,l,k,N):
    b.k=k; sn,p,e=b.solve_orbit(s,l); qn,err,j=b.solve_segment(q.copy(),l,sn,p,e); row,sn=check(qn,sn,l,k,N,q); return row,qn,sn

def run(N):
    a=json.load(open('/tmp/comp008-55.json')); j=min(range(len(a['rows'])),key=lambda i:abs(a['rows'][i]['l']-.22774)); old=a['rows'][j]; l,k=old['l'],old['k'];s=np.array(a['saddles'][j]);q=np.array(a['segments'][j])[55-N:56+N]
    b.k=k; sn,p,e=b.solve_orbit(s,l);q,_,_=b.solve_segment(q,l,sn,p,e); row,s=check(q,s,l,k,N); rows=[row]; states=[dict(q=q.tolist(),s=s.tolist())]; trials=[]; print('start',N,row,flush=True)
    beam=[(row,q,s)]; h=.002
    for count in range(100):
        if l>=1:break
        ln=min(1.,l+h); accepted=[]; tried=set()
        for old,q,s in beam:
            for dk in [0.,-.002,.002,-.004,.004,-.006,.006]:
                kn=round(old['k']+dk,6)
                if kn in tried or not 0<kn<2:continue
                tried.add(kn)
                try:
                    row,qn,sn=step(q,s,ln,kn,N);accepted.append((row,qn,sn));trials.append(dict(l=ln,k=kn,parent=old['k'],ok=True,D=row['D'],margin=row['margin'],mu=row['mu']))
                except (ValueError,np.linalg.LinAlgError) as e:trials.append(dict(l=ln,k=kn,parent=old['k'],ok=False,reason=str(e)))
        if not accepted:
            h/=2;print('no accepted',N,ln,'h',h,flush=True)
            if h<.000125:break
            continue
        accepted.sort(key=lambda x:x[0]['k']); best=max(accepted,key=lambda x:min(x[0]['D'],.5)*min(x[0]['margin'],.3)); inds=set(np.linspace(0,len(accepted)-1,min(5,len(accepted))).round().astype(int));beam=[accepted[i] for i in sorted(inds)]
        if all(x[0]['k']!=best[0]['k'] for x in beam):beam.append(best)
        l=ln;rows.append(best[0]);states.append(dict(q=best[1].tolist(),s=best[2].tolist()));print('row',N,l,len(accepted),'k range',accepted[0][0]['k'],accepted[-1][0]['k'],'best',best[0],flush=True);h=min(.002,h*1.25)
    return dict(N=N,rows=rows,states=states,trials=trials,frontier=[dict(row=r,q=q.tolist(),s=s.tolist()) for r,q,s in beam])
if __name__=='__main__':
 N=int(sys.argv[1]);a=run(N);json.dump(a,open(f'/tmp/region009-{N}.json','w'),indent=1)
