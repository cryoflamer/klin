import json
import mpmath as mp
mp.mp.dps=100
# Independent direct composition and analytic matrix product; no polynomial truncation.
def step(z,i,D):
    x,y=z; b=y-D*mp.sin(x)/2; h=(-2,2)[i]; X=x+h*mp.asin(b); Y=b-D*mp.sin(X)/2
    g=-D*mp.cos(x)/2; G=-D*mp.cos(X)/2; H=h/mp.sqrt(1-b*b)
    return (X,Y),mp.matrix([[1+H*g,H],[g+G*(1+H*g),1+G*H]])
def ret(z,D,n):
    J=mp.eye(2)
    for i in range(2*n):
        z,A=step(z,i%2,D);J=A*J
    return z,J
D0=mp.sqrt(3)/2;c=(36+21*mp.sqrt(3))/128;b=(70713+40824*mp.sqrt(3))/256
rows=[]
for sx in ['-.001','-.0001','-.00001']:
    x=mp.mpf(sx)
    def eq(D):
        z=(x,(1+D/2)*mp.sin(x));w,_=ret(z,D,2)
        return w[1]+(D/2-1)*mp.sin(w[0])
    D=mp.findroot(eq,(D0,D0+x**4),tol=mp.mpf('1e-95'));z=(x,(1+D/2)*mp.sin(x));w,J=ret(z,D,3)
    v=(D-D0)/x**4; t=(2-J[0,0]-J[1,1])/x**8;cl=mp.norm(mp.matrix(z)-mp.matrix(w));de=mp.det(J)-1
    assert cl<mp.mpf('1e-85') and abs(de)<mp.mpf('1e-85') and abs(v/c-1)<mp.mpf('1e-4') and abs(t/b-1)<mp.mpf('1e-4')
    rows.append({k:mp.nstr(a,60) for k,a in dict(x=x,y=z[1],D=D,detuning_ratio=v,trace_ratio=t,relative_detuning_error=v/c-1,relative_trace_error=t/b-1,closure=cl,det_error=de).items()})
print(json.dumps(rows,indent=2));print('mpmath',mp.__version__)
