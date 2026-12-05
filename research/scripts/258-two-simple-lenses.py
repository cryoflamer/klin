import numpy as np
import math

R=1.; D=2.6; a=D/2
errs=[]
for p in np.linspace(-.1,.1,11):
    for q in np.linspace(-.1,.1,11):
        v=np.array([np.cosh(q),np.sinh(q)])
        b=q+np.arcsinh(-p); P=np.array([-a+R*np.cosh(b),R*np.sinh(b)])
        z=P-np.array([a,0.]); bb=2*(z[0]*v[0]-z[1]*v[1]); cc=z[0]**2-z[1]**2-R**2
        roots=np.roots([1,bb,cc]); t=min(r.real for r in roots if abs(r.imag)<1e-9 and r.real>0); H=P+t*v
        n=(H-np.array([a,0.]))/R
        out=v-2*(v[0]*n[0]-v[1]*n[1])*n
        newv=out*np.array([-1,1]); Q=H*np.array([-1,1]); q1=np.arcsinh(newv[1]); z=Q-np.array([-a,0.]); p1=-(newv[0]*z[1]-newv[1]*z[0])/R
        pp=D/R*np.sinh(q)-p; qq=2*np.arcsinh(pp)-q
        errs.append(max(abs(pp-p1),abs(qq-q1)))
print(len(errs),max(errs))
for D in [4.5,6.,10.]:
    a=1.; L=D-2*a; ps=L/2-a; s0=math.sqrt(1+ps/a); qs=-math.atanh(1/s0); err=0; count=0
    for dp in np.linspace(-.005,.005,11):
        for dq in np.linspace(-.005,.005,11):
            p,q=ps+dp,qs+dq; theta=-2*math.atan(math.exp(q)); v=np.array([math.cos(theta),math.sin(theta)]);s=math.sqrt(1+p/a)
            t=(v[0]-s)/v[1]; P=np.array([a*t*t,2*a*t])
            roots=np.roots([v[1]**2/(4*a),v[0]+P[1]*v[1]/(2*a),P[0]+P[1]**2/(4*a)-D]); T=min(x.real for x in roots if abs(x.imag)<1e-10 and x.real>0); H=P+T*v
            n=np.array([1,H[1]/(2*a)]);n/=np.linalg.norm(n); u=-(v-2*np.dot(v,n)*n); P1=np.array([D,0])-H
            rr=(P1[0]-a)*u[1]-P1[1]*u[0]; p1=rr*u[1]; q1=math.log(abs(u[1]/(1+u[0])))
            pp=L/math.cosh(q)**2-p; ss=math.sqrt(1+pp/a); qq=math.log((ss-1)/(ss+1))-q
            err=max(err,abs(pp-p1),abs(qq-q1));count+=1
    print(D,count,err,ps,qs,4*a/L)
