import mpmath as m
import json,sys
m.mp.dps=80
rt=m.sqrt(3); c=3*rt/128

def step(z,R,D,i):
 x,y=z; h=(-2,2)[i]; r=(1,R)[i]; b=y-D*m.sin(x)/2; X=x+h*m.asin(b/r);Y=b-D*m.sin(X)/2
 g=-D*m.cos(x)/2; j=h/m.sqrt(r*r-b*b); g1=-D*m.cos(X)/2
 J=m.matrix([[1+j*g,j],[g+g1*(1+j*g),1+g1*j]])
 return (X,Y),J

def evaluate(a,e,sign):
 R=1+e*a*a; D0=(R-1+m.sqrt((R-1)**2+3*R))/2
 def start(D):return (a,((1 if sign==1 else 0)+D/2)*m.sin(a))
 # Fix J1/J2 (+) or Fix -J1/-J2 (-); F² z on second fixed line
 def E(d):
  D=D0+d;z=start(D)
  for i in (0,1,0,1):z,_=step(z,R,D,i)
  return (z[1]+(D/2-(R if sign==1 else 0))*m.sin(z[0]))/a
 B=2+sign*rt; predicted=-e*B/32+c*(3-sign)*B*B/2
 d=m.findroot(E,(predicted*a**4, (predicted+1)*a**4),tol=m.mpf('1e-72')); D=D0+d
 z0=start(D); z=z0; J=m.eye(2)
 for i in (0,1,0,1,0,1):z,j=step(z,R,D,i);J=j*J
 closure=m.norm(m.matrix(z)-m.matrix(z0));defect=2-J[0,0]-J[1,1]
 # Hrr=(3/4)epsilon rho²-24c(3-sign)rho⁴; Htt/rho²=-36c sign rho⁴
 predtrace=(m.mpf(3)/4*e*B-24*c*(3-sign)*B*B)*(-36*c*sign*B*B)
 assert closure<m.mpf('1e-65') and abs(m.det(J)-1)<m.mpf('1e-65')
 return {k:m.nstr(v,40) for k,v in dict(a=a,e=e,sign=sign,R=R,D=D,d=d,d_scaled=d/a**4,d_prediction=predicted,defect_scaled=defect/a**8,defect_prediction=predtrace,closure=closure,det_error=abs(m.det(J)-1)).items()}
rows=[]
for a in map(m.mpf,['.001','.0001']):
 for sign in (1,-1):
  for e in (-4,0,4,32):rows.append(evaluate(a,m.mpf(e),sign))
for r in rows: print('a',r['a'],'e',r['e'],'sign',r['sign'],'d/a^4',r['d_scaled'][:16],r['d_prediction'][:16],'defect/a^8',r['defect_scaled'][:16],r['defect_prediction'][:16])
print('Python',sys.version,'mpmath',m.__version__)
open('check.json','w').write(json.dumps(rows,indent=2)+'\n')
