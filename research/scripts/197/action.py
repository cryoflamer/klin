import mpmath as m
import json,sys
m.mp.dps=75
c=3*m.sqrt(3)/128
xr=m.mpf('8.8892564137184851')
def geom(lam,xi):
 eta=1+32*c/3*xi*lam**2
 D=(eta-1+m.sqrt((eta-1)**2+3*eta))/2-c*lam**4
 return eta,D

def step(z,eta,D,i):
 x,y=z; R=(1,eta)[i]; h=(-2,2)[i]; b=y-D*m.sin(x)/2; X=x+h*m.asin(b/R); Y=b-D*m.sin(X)/2
 # primitive of y' dx' - y dx, normalized at centered zero
 A=-D*(m.sin(x/2)**2+m.sin(X/2)**2)+h*b*b/(R+m.sqrt(R*R-b*b))
 g=-D*m.cos(x)/2;j=h/m.sqrt(R*R-b*b);g1=-D*m.cos(X)/2
 J=m.matrix([[1+j*g,j],[g+g1*(1+j*g),1+g1*j]])
 return (X,Y),A,J

def orbit(lam,xi,k):
 eta,D=geom(lam,xi);sign=1 if k==2 else -1
 u=(xi-sign*m.sqrt(xi*xi-18*k))/(3*k);B=2+sign*m.sqrt(3)
 guess=m.sqrt(u/B)
 def start(a):return (a,((1 if sign==1 else 0)+D/2)*m.sin(a))
 def eq(a):
  z=start(a*lam)
  for i in (0,1,0,1):z,_,_=step(z,eta,D,i)
  return (z[1]+(D/2-(eta if sign==1 else 0))*m.sin(z[0]))/(c*lam**5)
 a=m.findroot(eq,(guess*m.mpf('.99'),guess*m.mpf('1.01')),tol=m.mpf('1e-55'))
 assert abs(a-guess)<m.mpf('.1')*guess
 z0=start(lam*a);z=z0;J=m.eye(2);A=0;points=[]
 for i in (0,1,0,1,0,1):
  points.append(z);z,s,j=step(z,eta,D,i);A+=s;J=j*J
 closure=m.norm(m.matrix(z)-m.matrix(z0));assert closure<m.mpf('1e-60');assert (J[0,0]+J[1,1])>2
 return dict(z=z0,points=points,A=A,scaled=A/(c*lam**6),trace=(J[0,0]+J[1,1]),closure=closure,det=m.det(J),u=(z0[0]/2/lam)**2+((2*z0[1]-z0[0])/lam)**2)
def diff(lam,xi):return orbit(lam,xi,4)['scaled']-orbit(lam,xi,2)['scaled']
fmt=lambda x:m.nstr(x,65)
def serial(obj):
 if isinstance(obj,dict):return {k:serial(v) for k,v in obj.items()}
 if isinstance(obj,(list,tuple)):return [serial(v) for v in obj]
 return fmt(obj)
z=m.findroot(lambda z:2*z**3-6*z*z+3*z-1,(2,3));a=m.sqrt((z-1)/(z*(2*z-1)));xr=3/a+3*a
rows=[]
for lam in map(m.mpf,['.1','.05','.025','.01','.005','.002']):
 root=m.findroot(lambda x:diff(lam,x),(xr-m.mpf('.1'),xr+m.mpf('.1')),tol=m.mpf('1e-52'))
 i,o=orbit(lam,root,2),orbit(lam,root,4)
 # fixed point action should approach negative leading critical energy
 checks=[]
 for xi in map(m.mpf,['8.7','9.1']):
  aa,bb=orbit(lam,xi,2),orbit(lam,xi,4)
  checks.append(dict(xi=xi,difference=bb['scaled']-aa['scaled']))
 rows.append(dict(lam=lam,xi=root,shift=(root-xr)/lam**2,eta=geom(lam,root)[0],D=geom(lam,root)[1],inner=i,outer=o,checks=checks,residual=o['scaled']-i['scaled']))
 print('lam',lam,'xi',fmt(root),'shift/lambda²',fmt((root-xr)/lam**2),'scaled action',fmt(i['scaled']),'residual',fmt(o['scaled']-i['scaled']),flush=True)
print(sys.version,m.__version__)
with open('results.json','w') as f:json.dump(serial(dict(xr=xr,rows=rows)),f,indent=2);f.write('\n')
