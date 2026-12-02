from oscillator import *
from scipy.linalg import eigh

def spectral_grid(N,L):
    x=np.linspace(-L,L,N,endpoint=False); k=2*np.pi*np.fft.fftfreq(N,d=2*L/N)
    row=np.fft.ifft(k*k/2).real;idx=np.arange(N)
    H=row[(idx[:,None]-idx[None,:])%N];H[np.diag_indices(N)]+=x*x/2+lam*x**4
    return eigh(H,subset_by_index=(0,111),eigvals_only=True)
E=spectrum(640,160)
for N,L in [(768,22),(1024,24)]:
    Ee=spectral_grid(N,L);print('independent target',N,L,max(abs(Ee-E[:112])),flush=True)
# Compare same fixed M8 profile on all levels through n=159, track branch by continuation.
f=np.load('fit8.npz');l,r,cc=f['l'],f['r'],f['cc'];N=384;ref=None;ovs=[]
for t in np.linspace(0,1,49)[1:]:
    e,V,ev,o,J,U=calc(l,r,t*cc,N,E,ref,t=t);ref=V;ovs.append(min(o))
print('extended overlap',min(ovs),'max levels',[(a,z,max(abs(e[a:z]))) for a,z in [(0,96),(96,112),(112,128),(128,160)]],flush=True)
for NN in [512,640]:
    vv=np.pad(V,((0,NN-N),(0,0)));ee,V2,ev2,o2,J2,U2=calc(l,r,cc,NN,E,vv);rr=np.linalg.norm(U2@vv-vv*ev,axis=0)
    print('extended',NN,[(a,z,max(abs(ee[a:z])),max(rr[a:z])) for a,z in [(0,96),(96,112),(112,128),(128,160)]],min(o2),flush=True)
print('coefficients',repr(l),repr(r),repr(cc),flush=True)
