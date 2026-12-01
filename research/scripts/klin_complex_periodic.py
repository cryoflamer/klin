#!/usr/bin/env python3
"""Find symmetric complex cycles of the universal map (requires mpmath).
Numerical evidence only: no interval certification or all-n isolation proof.
n denotes the number of fourth iterates; full map period divides 4*n.
"""
import argparse
import mpmath as mp

def experiment(name, n, digits):
    mp.mp.dps = digits
    f, inv, df, A = {
        "wedge": (lambda x: x+x*x/2, lambda x: mp.sqrt(1+2*x)-1, lambda x: 1+x, 2),
        "lens": (mp.sin, mp.asin, mp.cos, 1),
        "exp": (mp.expm1, mp.log1p, mp.exp, 1),
    }[name]
    def iterate(x, y, count, jac=False):
        M = mp.eye(2)
        radius = mp.sqrt(abs(x)**2+abs(y)**2)
        for _ in range(count):
            u = inv(f(x+y)-f(x))
            if jac:
                ux = (df(x+y)-df(x))/df(u)
                uy = df(x+y)/df(u)
                M = mp.matrix([[ux, uy], [ux-1, uy-1]]) * M
            x, y = u, u-x-y
            radius = max(radius, mp.sqrt(abs(x)**2+abs(y)**2))
        return x,y,M,radius
    def yy(x):
        return inv(2*f(x))-x
    def shooting(x):
        u,v,_,_ = iterate(x, yy(x), 2*n)
        return f(u+v)-2*f(u)
    seed = mp.sqrt(mp.pi*1j/(A*n))
    x = mp.findroot(shooting, (seed*mp.mpf(".95"),seed*mp.mpf("1.05")),
                    tol=mp.power(10,-digits+12),maxsteps=80)
    y=yy(x)
    u,v,M,radius=iterate(x,y,4*n,True)
    hx,hy,_,_=iterate(x,y,2*n)
    return dict(model=name,n=n,digits=digits,x=x,y=y,max_radius=radius,
                residual=max(abs(x-u),abs(y-v)),half_return_distance=max(abs(x-hx),abs(y-hy)),
                trace_defect=M[0,0]+M[1,1]-2,det_defect=mp.det(M)-1)

if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n",nargs="+",type=int,default=[16,32,64,128])
    parser.add_argument("--digits",type=int,default=260)
    parser.add_argument("--model",nargs="+",choices=["wedge","lens","exp"],default=["wedge","lens","exp"])
    args=parser.parse_args()
    for name in args.model:
        for n in args.n:
            if n < 2 or n%2: parser.error("n must be positive and even")
            result=experiment(name,n,args.digits)
            print(" ".join(f"{k}={mp.nstr(v,14) if not isinstance(v,(int,str)) else v}" for k,v in result.items()),flush=True)
