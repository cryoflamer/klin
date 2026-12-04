import sympy as s
import numpy as np
z,a,y=s.symbols('z a y', real=True, nonzero=True)
v=s.symbols('v',positive=True)
w,W=s.symbols('w W'); f=s.Function('f')
sp=(a+z)**2+y*y; sm=(a-z)**2+y*y
Qy=(f(sp)+f(sm))/(2*a); Qz=((a+z)*f(sm)-(a-z)*f(sp))/(2*a*y)
E=s.simplify(2*a*y*y*(s.diff(Qz,y)-s.diff(Qy,z)))
print('sympy',s.__version__)
for j in [1,3]: print(j,s.simplify(s.diff(E,z,j).subs(z,0)/s.factorial(j)))
D=lambda e:s.diff(e,v)+s.diff(e,w)*W+s.diff(e,W)*(W/(4*v)-w/(8*a*a*v))
w2=D(W); w3=D(w2); w4=D(w3)
E3=s.factor(-32*a**4*v*w4/3+8*a**4*w3/3-16*a*a*v*w3-2*W)
k=s.solve(E3,W)[0]
print('E3 reduced',E3,'wprime',s.factor(k),'compat',s.factor(s.diff(k,v)+s.diff(k,w)*k-w2.subs(W,k)))
err=0.; err_area=0.; count=0
for D0 in [.4,1.,1.6]:
 R=1.; a0=D0/2; l=R-a0
 for rho in [1.1*l,2*l,5*l,10.]:
  h=np.sqrt(rho*rho-l*l); ts=l/rho
  for i in range(-3,4):
   for j in range(-3,4):
    X=i*.001*min(h,l,D0); Y=-h+j*.001*min(h,l,D0)
    r=np.hypot(X,Y); q=np.arctan2(X,-Y); P=(r*r-h*h)/(2*R*rho)
    t1=(R*R+rho*rho-(X+a0)**2-Y*Y)/(2*R*rho);t2=(R*R+rho*rho-(X-a0)**2-Y*Y)/(2*R*rho)
    p1=ts-P-a0*r*np.sin(q)/(R*rho); p2=ts-P+a0*r*np.sin(q)/(R*rho)
    err=max(err,abs(p1-t1),abs(p2-t2),abs(t2-t1-D0/R*r/rho*np.sin(q)))
    mat=np.array([[X/(R*rho),Y/(R*rho)],[-Y/(r*r),X/(r*r)]])
    err_area=max(err_area,abs(np.linalg.det(mat)-1/(R*rho)));count+=1
print('numpy',np.__version__, 'count',count,'max transport error',err,'max determinant error',err_area)
