from local import *
import math
# All phase values shot at fixed iterate count by secant, no interpolation of crossing.
# Float geometry audit of each anchor step: intended hit and previous hit on exposed arcs.
def audit(x,y,eta,D,i):
    th=float(x)+(math.pi if i==0 else 0); vx,vy=math.cos(th),math.sin(th);nx,ny=-vy,vx
    D=float(D); R=[1.,float(eta)]; C=[-D/2,D/2]; eps=[1.,-1.]; pts=[]
    for j in (i,1-i):
        p=-float(y)-C[j]*nx; rad=R[j]; disc=rad*rad-p*p
        if disc<=0:raise ValueError('no intersection')
        sign=eps[j]*(1 if j==i else -1)
        r=math.sqrt(disc);pts.append((C[j]+p*nx+sign*r*vx,p*ny+sign*r*vy))
    margins=[]
    for j,(rx,ry) in zip((i,1-i),pts):
        dist=(rx-C[1-j])**2+ry**2-R[1-j]**2
        margins.append(dist if j==0 else -dist)
    t=(pts[0][0]-pts[1][0])*vx+(pts[0][1]-pts[1][1])*vy
    return min(*margins,t)

def propagate(z,l,eta,D,inv,check=False):
    x=2*l*z[0];y=l*(z[0]+z[1]/2);margin=100.
    for i in (range(5,-1,-1) if inv else range(6)):
        rad=eta if i%2 else 1;h=2 if i%2 else -2;s=1 if inv else -1
        if check and not inv:margin=min(margin,audit(x,y,eta,D,i%2))
        b=y+s*D*m.sin(x)/2;x-=s*h*m.asin(b/rad);y=b+s*D*m.sin(x)/2
        if check and inv:margin=min(margin,audit(x,y,eta,D,i%2))
    return (x/(2*l),(2*y-x)/l),margin

def run(row,seed,degree,precision,phases):
    m.mp.dps=precision;l,eta,D=map(m.mpf,[row['l'],row['eta'],row['D']]);seed=m.mpf(seed)
    B=[]
    for side,b in enumerate(row['branches']):
        co=[list(map(m.mpf,b[k][:degree+1])) for k in ['qs','ps']];ev=m.mpf(b['ev']);inv=side==0
        def start(t):return tuple(poly(v,t) for v in co)
        z=start(seed);mar=100.;n=0
        while n<10000:
            z1,mg=propagate(z,l,eta,D,inv,True);mar=min(mar,mg);n+=1
            if z[0]*z1[0]<=0:break
            z=z1
        else:raise RuntimeError('no crossing')
        print('anchor',row['l'],seed,degree,precision,side,n,'min margin',mar,'q interval',m.nstr(z[0],8),m.nstr(z1[0],8),flush=True)
        B.append((co,ev,inv,n,mar,z,z1))
    # Sample a common interval around q=0 covering one step of outer branch.
    width=abs(B[1][-1][0]-B[1][-2][0]);targets=[m.mpf(f)*width for f in phases]
    vals=[]
    for side,(co,ev,inv,n,mar,z,z1) in enumerate(B):
        def shoot(t):
            z=tuple(poly(v,t) for v in co)
            for j in range(n):z,_=propagate(z,l,eta,D,inv)
            return z
        for qtar in targets:
            t0=seed/ev;t1=seed
            # secant, keep actual final coordinates and residual
            zz0=shoot(t0);zz1=shoot(t1)
            for it in range(12):
                if abs(zz1[0]-qtar)<m.mpf(10)**(-precision+8):break
                t2=t1-(zz1[0]-qtar)*(t1-t0)/(zz1[0]-zz0[0]);t0,t1=t1,t2;zz0,zz1=zz1,shoot(t2)
            assert abs(zz1[0]-qtar)<m.mpf(10)**(-precision+8)
            vals.append(dict(side=side,q=qtar,p=zz1[1],t=t1,n=n,residual=zz1[0]-qtar,iterations=it,anchor_margin=mar))
    gaps=[vals[len(targets)+i]['p']-vals[i]['p'] for i in range(len(targets))]
    print('gaps',row['l'],seed,degree,precision,[m.nstr(g,12) for g in gaps],flush=True)
    return dict(l=l,seed=seed,degree=degree,precision=precision,width=width,values=vals,gaps=gaps)
if __name__=='__main__':
    rows=json.load(open('local.json'));out=[]
    # largest scale first; repeat with smaller seed and higher working precision.
    for j,s,n,p,ph in [(2,'.001',16,45,['-.5','-.25','0','.25','.5']),(2,'.0005',16,65,['-.5','-.25','0','.25','.5']),(1,'.001',16,45,['-.5','0','.5'])]:
        out.append(run(rows[j],s,n,p,ph));json.dump(ser(out),open('trace.json','w'),indent=2);open('trace.json','a').write('\n')
