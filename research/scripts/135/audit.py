from roots import *
import glob
k=1.1813714997082354
c=(1-np.sqrt(1+4*k))/2;alpha=np.arccos(c)/2;ds=2/(2-c);sa,ca=np.sin(alpha),np.cos(alpha)
count=0;err=0.;hmin=1.;fmin=10.;vmin=10.
for fn in sorted(glob.glob('f[0-9]*[pn].log')):
 a=open(fn).read().split();p,q,kind=map(int,a[:3]);x=float(a[4]);z,_=initial(x,k,kind)
 for j in range(q):
  P,Y=z;d=ds*(1+2*P);vt=-np.sqrt(ds)*Y*np.tan(alpha);h=1-(d+vt*vt)/2;vx=vt*ca-np.sqrt(d)*sa;vy=vt*sa+np.sqrt(d)*ca;T1=2*np.sqrt(d)/ca;b=sa*vx+ca*vy;T2=(b+np.sqrt(b*b+4*ca*ca*h))/ca
  assert h>0 and 0<T2<T1 and vx<0
  # propagate to opposite wall, reflect, mirror and reconstruct canonical coordinates
  pos=np.array([h*ca/sa+vx*T2,h+vy*T2-T2*T2/2]);vel=np.array([vx,vy-T2]);normal=np.array([sa,ca]);e=np.array([-ca,sa]);vout=vel-2*(vel@normal)*normal
  dn=(vout@normal)**2;vtn=vout@e;actual=np.array([(dn/ds-1)/2,-vtn/(np.sqrt(ds)*np.tan(alpha))]);nxt,_=step(z,k)
  err=max(err,np.max(abs(actual-nxt)),abs(pos@normal));hmin=min(hmin,h);fmin=min(fmin,T2,T1-T2);vmin=min(vmin,-vx);count+=1;z=nxt
 print(fn,q,kind,'wind',winding(initial(x,k,kind)[0],k,q))
print('AUDIT',count,err,hmin,fmin,vmin)
