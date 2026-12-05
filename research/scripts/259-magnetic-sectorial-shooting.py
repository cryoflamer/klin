"""Finite-horizon sectorial branch shooting, Research 259 (not certified Stokes data)."""
import mpmath as m
import json
from pathlib import Path
m.mp.dps=50
I=m.j
Q=lambda a,b:m.mpf(a)/b
co=[0,I,0,-11*I/8,Q(47,16),831*I/128,-Q(939,64),-35433*I/1024,Q(85551,1024),6715411*I/32768,-Q(2088155,4096),-335653073*I/262144]

def graph(x,deg):
    g=d=0
    for a in reversed(co[:deg+1]):d=d*x+g;g=g*x+a
    return g,d

def step(x,y,dx,dy):
    a=Q(1,2)-x;b=1-y;s=a*a+b*b/2;d=(4*s-(s+Q(1,4))**2)/2
    c=(s+Q(1,4))**2/(2*s)-1;k=(s+Q(1,4))*m.sqrt(d)/s
    ds=-2*a*dx-b*dy;dc=(Q(1,2)-1/(32*s*s))*ds;dk=k*(1/(s+Q(1,4))+(Q(7,4)-s)/(2*d)-1/s)*ds
    return c*a+k*b/2-Q(1,2),-k*a+c*b+1,dc*a-c*dx+dk*b/2-k*dy/2,-dk*a+k*dx+dc*b-c*dy

def ret(x,y,dx,dy,N,rev=False):
    if rev:x,dx=-m.conj(x),-m.conj(dx);y,dy=m.conj(y),m.conj(dy)
    for _ in range(4*N):
        x,y,dx,dy=step(x,y,dx,dy)
        if max(abs(x),abs(y))>m.mpf('.8'):raise ValueError('left local chart')
    if rev:x,dx=-m.conj(x),-m.conj(dx);y,dy=m.conj(y),m.conj(dy)
    return x,y,dx,dy

def shoot(x,N,deg=11,rev=False,guess=None):
    y=graph(x,deg)[0] if guess is None else guess
    for it in range(10):
        X,Y,dx,dy=ret(x,y,0,1,N,rev)
        g,d=graph(X,deg);R=Y-g;D=dy-d*dx
        correction=R/D
        y-=correction
        if abs(correction)<m.mpf('1e-37'):break
    else:raise ValueError('not converged')
    return y,X,R,D,it+1

def sample(name):
    x=m.mpf('.18')*m.exp(-I*m.pi/8) if name=='attract' else m.mpf('.22')*I
    out=[];guess=None
    for n in (64,256,1024) if name=='attract' else (64,256,1024,4096):
        y,X,R,D,it=shoot(x,n,guess=guess);guess=y
        row=dict(name=name,N=n,x=[m.nstr(x.real,48),m.nstr(x.imag,48)],y=[m.nstr(y.real,48),m.nstr(y.imag,48)],x_end=[m.nstr(X.real,48),m.nstr(X.imag,48)],end_abs=m.nstr(abs(X),12),residual=m.nstr(abs(R),12),derivative=m.nstr(abs(D),12),iters=it)
        if n>=1024:
            y9,*_=shoot(x,n,deg=9,guess=y)
            row['terminal_order9_difference']=m.nstr(abs(y9-y),30)
        if n==4096:
            yr,*_=shoot(x,n,rev=True,guess=m.conj(y))
            row['reverse_conjugate_difference']=m.nstr(abs(yr-m.conj(y)),30)
        out.append(row);print(row,flush=True)
        Path('sector-'+name+'.json').write_text(json.dumps(out,indent=2)+'\n')
    return out

if __name__=='__main__':
    import sys
    x=m.mpc('.12','.03');y=m.mpc('-.02','.11')
    a=step(x,y,1,0);b=step(x,y,0,1)
    assert abs(a[2]*b[3]-a[3]*b[2]-1)<m.mpf('1e-45')
    assert max(abs(a[j+2]-m.diff(lambda t:step(t,y,0,0)[j],x)) for j in (0,1))<m.mpf('1e-45')
    assert max(abs(z-w) for z,w in zip(ret(*ret(x,y,0,0,1)[:2],0,0,1,True)[:2],(x,y)))<m.mpf('1e-45')
    sample(sys.argv[1] if len(sys.argv)>1 else 'attract')
