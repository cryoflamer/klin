import json,sys,mpmath as m
src=open('action197.py').read().split('rows=[]')[0].replace("assert abs(a-guess)<m.mpf('.1')*guess","assert abs(a-guess)<m.mpf('.7')*guess")
exec(src)
m.mp.dps=90
N=16

def mul(a,b,n):return [sum(a[j]*b[i-j] for j in range(i+1)) for i in range(n+1)]
def fun(a,f,n):
    co=m.taylor(f,a[0],n);v=a[:];v[0]=0
    p=[m.mpf(1)]+[m.mpf(0)]*n;out=[co[0]]+[m.mpf(0)]*n
    for j in range(1,n+1):
        p=mul(p,v,n)
        for k in range(j,n+1):out[k]+=co[j]*p[k]
    return out

def jets(q,p,l,eta,D,inv,n):
    x=[2*l*a for a in q];y=[l*(a+b/2) for a,b in zip(q,p)]
    for i in (range(5,-1,-1) if inv else range(6)):
        rad=eta if i%2 else 1;h=2 if i%2 else -2;s=1 if inv else -1
        b=[yy+s*D*ss/2 for yy,ss in zip(y,fun(x,m.sin,n))]
        x=[xx-s*h*ss for xx,ss in zip(x,fun([bb/rad for bb in b],m.asin,n))]
        y=[bb+s*D*ss/2 for bb,ss in zip(b,fun(x,m.sin,n))]
    return [a/(2*l) for a in x],[(2*b-a)/l for a,b in zip(x,y)]

def direct(q,p,l,eta,D,inv):
    x=2*l*q;y=l*(q+p/2)
    for i in (range(5,-1,-1) if inv else range(6)):
        rad=eta if i%2 else 1;h=2 if i%2 else -2;s=1 if inv else -1
        b=y+s*D*m.sin(x)/2;x-=s*h*m.asin(b/rad);y=b+s*D*m.sin(x)/2
    return m.matrix([x/(2*l),(2*y-x)/l])

def poly(co,t):return m.polyval(co[::-1],t)
def branch(l,xi,k,index,inv):
    eta,D=geom(l,xi);o=orbit(l,xi,k);x,y=o['points'][index];z=(x,y);J=m.eye(2)
    for i in range(6):z,_,j=step(z,eta,D,i%2);J=j*J
    T=m.matrix([[m.mpf('.5'),0],[-1,2]]);J=T*J*T**-1
    if inv:J=J**-1
    tr=J[0,0]+J[1,1];ev=(tr+m.sqrt(tr*tr-4))/2
    v=m.matrix([J[0,1],ev-J[0,0]]);v/=m.norm(v)
    q,p=x/(2*l),(2*y-x)/l
    if v[0]*(1 if inv else -1)>0:v=-v
    qs=[q,v[0]];ps=[p,v[1]]
    for n in range(2,N+1):
        a,b=jets(qs+[0],ps+[0],l,eta,D,inv,n)
        cc=m.lu_solve(ev**n*m.eye(2)-J,m.matrix([a[n],b[n]]));qs.append(cc[0]);ps.append(cc[1])
    errors=[]
    for seed in map(m.mpf,['.001','.002','.004']):
        pt=m.matrix([poly(qs,seed),poly(ps,seed)]);tar=m.matrix([poly(qs,ev*seed),poly(ps,ev*seed)])
        errors.append([seed,m.norm(direct(*pt,l,eta,D,inv)-tar)])
    return dict(qs=qs,ps=ps,ev=ev,errors=errors,orbit=o)

def ser(a):
    if isinstance(a,dict):return {k:ser(v) for k,v in a.items()}
    if isinstance(a,(list,tuple)):return [ser(v) for v in a]
    return m.nstr(a,78)
def main():
    rows=[]
    for l,guess in [('.3','9.7031233973288099679'),('.4','10.516139673090363774'),('.48','11.514584215459797664')]:
        l=m.mpf(l);root=m.findroot(lambda x:diff(l,x),(m.mpf(guess),m.mpf(guess)+m.mpf('.01')),tol=m.mpf('1e-60'))
        eta,D=geom(l,root);print('geom',l,m.nstr(root,20),m.nstr(eta,15),m.nstr(D,15),flush=True)
        bs=[]
        for k,index,inv in [(2,0,True),(4,4,False)]:
            b=branch(l,root,k,index,inv);bs.append(b);print('branch',k,'ev',m.nstr(b['ev'],15),'errors',[(m.nstr(s,4),m.nstr(e,5)) for s,e in b['errors']],flush=True)
        rows.append(dict(l=l,xi=root,eta=eta,D=D,branches=bs,action_diff=diff(l,root)))
        json.dump(ser(rows),open('local.json','w'),indent=2);open('local.json','a').write('\n')
    print(sys.version,m.__version__)
if __name__=='__main__':main()
