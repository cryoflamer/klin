import numpy as np,sys,json,glob
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'90'))
from wedge import orbit,parent

def audit(z,k,n):
    o=orbit(np.array(z),k,n);P,Y=o.T;r=np.sqrt(1+2*P);c=(1-np.sqrt(1+4*k))/2;alpha=np.arccos(c)/2;sa,ca=np.sin(alpha),np.cos(alpha);ds=2/(2-c);d=ds*r*r;tau=-ds*r*Y*np.tan(alpha);height=1-(d*d+tau*tau)/(2*d);vt=tau/np.sqrt(d);vx=vt*ca-np.sqrt(d)*sa;vy=vt*sa+np.sqrt(d)*ca
    x=height*ca/sa;h=sa*x+ca*height;b=sa*vx+ca*vy
    T1=2*np.sqrt(d)/ca;T2=(b+np.sqrt(np.maximum(0,b*b+2*ca*h)))/ca
    valid=(height>0)&(T2>0)&(T2<T1)&(vx<0)
    normal=sa*vx+ca*(vy-T2);tang=-ca*vx+sa*(vy-T2);d2=normal**2;tau2=tang*np.sqrt(d2);actual=np.stack(((d2/ds-1)/2,-tau2/(np.tan(alpha)*np.sqrt(d2*ds))),axis=1);expected=np.roll(o,-1,axis=0)
    err=np.max(abs(actual[valid]-expected[valid])) if valid.any() else np.nan
    print('audit',n,'alpha',np.degrees(alpha),'height',height.min(),height.max(),'invalid height',sum(height<=0),'positive vx',sum(vx>=0),'same wall',sum((height>0)&(T1<=T2)),'valid',sum(valid),'error',err,'min1+t',min(r+Y),'max1+t',max(r+Y),flush=True)
if __name__=='__main__':
 D={(d['q'],d['k']):d for f in glob.glob(sys.argv[1]+'/*.out') for l in open(f) if l.startswith('{') for d in [json.loads(l)]}
 k=.90204825;z,J,C=parent(k,7);audit(z,k,7)
 for q in [89,233,377,987,1597]:
  for x in D[q,'0.90204825']['x']:audit([float(x),0],k,7*q)
