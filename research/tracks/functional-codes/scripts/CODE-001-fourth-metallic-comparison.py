import numpy as np
from numba import njit
import math, json

@njit
def trace(code,k,I0,N):
    s=math.sqrt(k*(2-k)); l=math.sqrt(2/s)
    x=math.sqrt(2*I0); y=0.; q=l*x; p=y/l+k*q/2
    xs=np.empty(N); ys=np.empty(N); angles=np.empty(N)
    sumw=0.; sumwd=0.; min_deriv=1.
    for j in range(N):
        xs[j]=x; ys[j]=y; angles[j]=math.atan2(y,x)
        if code==0:
            P=k*q-p; z=P; d=1.
        elif code==1:
            P=k*(q+.5*q*q)-p
            if 1+2*P<=0: raise ValueError('wedge inverse')
            d=math.sqrt(1+2*P); z=2*P/(1+d)
        else:
            P=k*math.sin(q)-p
            if abs(P)>=1: raise ValueError('lens inverse')
            z=math.asin(P); d=math.sqrt(1-P*P)
        min_deriv=min(min_deriv,d)
        Q=2*z-q
        X=Q/l; Y=l*(P-k*Q/2)
        inc=math.atan2(x*Y-y*X,x*X+y*Y)
        w=math.sin(math.pi*(j+.5)/N)**4
        sumw+=w; sumwd+=w*inc
        x,y,q,p=X,Y,Q,P
    idx=np.argsort(angles)
    area2=0.; maxgap=0.
    for j in range(N):
        u=idx[j]; v=idx[(j+1)%N]
        area2+=xs[u]*ys[v]-ys[u]*xs[v]
        gap=angles[v]-angles[u]
        if j==N-1: gap+=2*math.pi
        maxgap=max(maxgap,gap)
    return area2/(4*math.pi),sumwd/sumw,maxgap,min_deriv

def main():
    theta=2*math.pi/(2+math.sqrt(5)); k=1+math.cos(theta)
    out=[]
    for code,name,beta in [(0,'linear',0.),(1,'wedge',k/(2*(2*k-1))),(2,'lens',.25)]:
        for I0 in [1e-3,5e-4,2.5e-4,1.25e-4]:
            for N in [32768,131072]:
                I,angle,gap,d=trace(code,k,I0,N)
                out.append(dict(code=name,N=N,I0=I0,I=I,angle=angle,beta_est=(angle-theta)/I,beta=beta,gap=gap,min_inverse_derivative=d))
    print(json.dumps(dict(k=k,theta=theta,rows=out),indent=2))
if __name__=='__main__': main()
