"""Compare orders 2--5 with the same DVR model, then fit 48 levels at order 5."""
import numpy as np
import scipy
import quartic as q
w=(8+np.sqrt(201))/16
C=7081/3456-275*np.sqrt(201)/9216
A4=189197/124416-2515*np.sqrt(201)/163296
B4=53889793/3317760-70793*np.sqrt(201)/311040
C4=896123/147456-3953*np.sqrt(201)/82944
A5=172581181/20528640-86445185*np.sqrt(201)/229920768
B5=5893995707/23224320-886147139*np.sqrt(201)/238878720
C5=11199798439/26542080-1051078147*np.sqrt(201)/382205952
order=2

def model(N,w,c):
    W,F,v,rot,D=q.grid(N)
    x2=np.sqrt(np.maximum(0,(q.B/2-v)/(2*q.B/3)))
    L=w*v+(275/384)*q.B**2*x2
    if order>=3:L+=q.B**3*(503/6048*x2**4+C*x2**2)
    if order>=4:L+=q.B**4*(A4*x2**5+B4*x2**3+C4*x2)
    if order>=5:L+=q.B**5*(A5*x2**6+B5*x2**4+C5*x2**2)
    L+=F@c[:q.M]
    R=(1-w)*v+F@c[q.M:]
    return (W*np.exp(1j*L))@W.T @ ((D*rot.conj())[:,None]*((W*np.exp(1j*R))@W.T)*rot)
q.model=model
if __name__=='__main__':
    q.M=48
    for order in (2,3,4,5):
        ph,V,ev,ov=q.calc(256,w,np.zeros(2*q.M))
        print('baseline',order,'max error',max(abs(ph)), 'min squared overlap',min(ov),flush=True)
    c,V,ev,J,initial,it=q.fit(256,w)
    print('fit',order,256,initial,it,'norm',np.linalg.norm(c),flush=True)
    old=c.copy();ref=np.pad(V,((0,512-len(V)),(0,0)))
    c,V,ev,J,initial,it=q.fit(512,w,c,ref)
    print('fit',order,512,initial,it,'norm',np.linalg.norm(c),'cond',np.linalg.cond(J),'delta',np.linalg.norm(c-old),flush=True)
    print('validation',order,768,q.validate(768,w,c,V,ev),flush=True)
    print('versions',np.__version__,scipy.__version__,flush=True)
