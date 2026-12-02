"""Independent first-hit propagation and monodromy for the one-active-wall family."""
import numpy as np
import json
phi=(1+np.sqrt(5.))/2
alpha=np.arctan(np.sqrt(phi**3));dstar=2/phi**2
sa,ca=np.sin(alpha),np.cos(alpha)
e=np.array([ca,sa]);n=np.array([-sa,ca]);n2=np.array([sa,ca]);mirror=np.array([-1.,1.]);gravity=np.array([0.,-1.])
def f(x):return x+x*x/2

def flight(P,Q):
    r=np.sqrt(1+2*P);p=r*Q+Q*Q/2;rp=np.sqrt(1+2*p)
    J=np.array([[Q/r,r+Q],[Q/(r*rp)-1/r,(r+Q)/rp-1]])
    return np.array([p,rp-r-Q]),J

def physical(P,Q):
    d=dstar*(1+2*P);p=-np.sqrt(dstar)*np.tan(alpha)*Q;qn=-np.sqrt(d)
    s=(1-(p*p+d)/2)/sa
    assert s>0 and d>0
    pos=s*e;v=p*e-qn*n
    b=n2@v;c=n2@pos
    t=(b+np.sqrt(b*b+2*ca*c))/ca
    t_same=2*(n@v)/ca
    assert t>0 and t<t_same
    hit=pos+v*t+gravity*t*t/2;incoming=(v+t*gravity)*mirror
    assert hit[1]>0
    p2=e@incoming;q2=n@incoming
    assert q2<0
    return np.array([(q2*q2-dstar)/(2*dstar),-p2/(np.sqrt(dstar)*np.tan(alpha))])

def kick(z,active):
    P,Q=z;g=.03*Q**2+.02*Q**3 if active else 0.;dg=.06*Q+.06*Q**2 if active else 0.
    return np.array([P+g,Q]),np.array([[1,dg],[0,1.]])

def check():
    ef=ec=ej=0.;ns=0
    for a in np.linspace(-.60,.60,1201):
        z0=np.array([f(a),0.]);z=z0.copy();J=np.eye(2)
        for i in range(4):
            # Wall 2 is active; initial point is just after its shift.
            nxt,D=flight(*z);other=physical(*z)
            ef=max(ef,np.max(abs(nxt-other)))
            z,S=kick(nxt,i%2==1);J=S@D@J;ns+=1
        ec=max(ec,np.max(abs(z-z0)))
        want=np.array([[1,4*a*a*(1+a)/(1-a)],[0,1.]])
        ej=max(ej,np.max(abs(J-want)))
    out=dict(states=ns,amplitude=0.60,max_flight=ef,max_cycle=ec,max_monodromy=ej)
    # The other unshifted family, starting at P=0 on active wall, is not protected.
    z0=np.array([0.,.25]);z=z0.copy()
    for i in range(4):z,_=kick(flight(*z)[0],i%2==1)
    out['other_family_defect']=float(np.max(abs(z-z0)))
    print(json.dumps(out));assert max(ef,ec,ej)<1e-12
if __name__=='__main__':check()
