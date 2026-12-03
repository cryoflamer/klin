import mpmath as mp
mp.mp.dps=70

def run(K,T):
    h=mp.acosh(1+K/2);tw=2*mp.pi
    P=mp.matrix([[mp.sinh((T-j)*h)/mp.sinh(T*h),mp.sinh(j*h)/mp.sinh(T*h)] for j in range(1,T)])
    Q=mp.matrix([[mp.sinh(h)*mp.coth(T*h),-mp.sinh(h)/mp.sinh(T*h)],[-mp.sinh(h)/mp.sinh(T*h),mp.sinh(h)*mp.coth(T*h)]])
    H=mp.matrix(T-1)
    for j in range(T-1):
        H[j,j]=2+K
        if j<T-2:H[j,j+1]=H[j+1,j]=-1
    U=lambda x:K/tw**2*(1-mp.cos(tw*x))
    D=lambda x:U(x)-K*x*x/2
    old=None
    for eps in map(mp.mpf,['.1','.05','.025','.0125','.00625']):
        e=mp.matrix([-mp.mpf('.7')*eps,eps]);v=P*e
        def fun(*u):
            x=[e[0],*u,e[1]];return tuple(2*x[j]-x[j-1]-x[j+1]+K/tw*mp.sin(tw*x[j]) for j in range(1,T))
        u=mp.findroot(fun,tuple(v),tol=mp.mpf('1e-62'),maxsteps=30);x=[e[0],*u,e[1]]
        exact=mp.fsum((x[j+1]-x[j])**2/2+(U(x[j])+U(x[j+1]))/2 for j in range(T))
        lin=(e.T*Q*e)[0]/2+(D(e[0])+D(e[1]))/2
        f=mp.matrix([K/tw*mp.sin(tw*z)-K*z for z in v]);r=mp.lu_solve(H,f)
        defect=lin+mp.fsum(D(z) for z in v);relax=defect-(f.T*r)[0]/2
        higher=relax+mp.fsum((K*mp.cos(tw*z)-K)*w*w/2 for z,w in zip(v,r))
        errors=[abs(z-exact) for z in [lin,defect,relax,higher]]
        slopes=[mp.log(a/b,2) for a,b in zip(old,errors)] if old else [mp.nan]*4
        print(str(K),T,str(eps),*[mp.nstr(z,12) for z in errors],*[mp.nstr(z,8) for z in slopes],flush=True);old=errors
if __name__=='__main__':
    for K in map(mp.mpf,['.45','.8']):
        for T in [4,8]:run(K,T)
