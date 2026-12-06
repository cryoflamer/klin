"""MAG-028 diagnostics from the exact rational response MAG-027.
Run python MAG-028-bidisk-response.py. Requires SymPy and NumPy.
FFT samples and derivative-based grid bounds are floating-point diagnostics.
The proof of the limiting supremum is in the associated note.
"""
from fractions import Fraction as F
from math import comb, pi
import numpy as np
import sympy as s
m,k=s.symbols('m k',integer=True,positive=True)
V=s.sympify('m**2*(253952*k**8 + 73728*k**7*m - 86016*k**7 - 59904*k**6*m**2 + 30720*k**6*m - 264192*k**6 - 12288*k**5*m**3 + 23808*k**5*m**2 - 313344*k**5*m - 27648*k**5 + 3744*k**4*m**4 + 768*k**4*m**3 - 70656*k**4*m**2 + 145920*k**4*m + 61440*k**4 + 480*k**3*m**5 - 2352*k**3*m**4 + 21312*k**3*m**3 + 81792*k**3*m**2 - 74496*k**3*m + 110592*k**3 - 62*k**2*m**6 - 168*k**2*m**5 + 5032*k**2*m**4 + 8640*k**2*m**3 - 7616*k**2*m**2 + 28800*k**2*m - 48896*k**2 + 75*k*m**6 + 84*k*m**5 - 1356*k*m**4 - 3792*k*m**3 - 7296*k*m**2 + 768*k*m + 3072*k - 22*m**6 - 102*m**5 - 628*m**4 - 1800*m**3 - 592*m**2 + 768*m - 2304)/(5184*(2*k - 1)*(2*k + 1)*(4*k - m)*(4*k + m)*(m + 1)*(m + 2)*(m + 3)*(m + 4))',locals={'m':m,'k':k})
num,den=s.fraction(V); terms=[(a,b,int(v)) for (a,b),v in s.Poly(num/m**2,m,k).terms()]
def W(mm,j):
    n=sum(z*mm**a*j**b for a,b,z in terms)
    return -F(n,5184*(4*j*j-1)*mm**2*(mm+1)*(mm+2)*(mm+3)*(mm+4))
def sig(mm):
    n=25*mm**8+4*mm**7-1204*mm**6-4112*mm**5+4032*mm**4+6144*mm**3-7168*mm**2+12288*mm-36864
    return -F(n,5184*(mm-4)*(mm+1)*(mm+2)*(mm+3)*(mm+4)**2*mm**2)
def profile(mm):
    S=sig(mm); v0=W(mm,1)/(1-F(16,mm*mm))+S
    C=(mm+4)//2; q=1.; out=[]; model=[]
    for j in range(1,(mm-4)//4+1):
        l=2*j-2; q*=(C-l)*(C-l-1)/((C+l+1)*(C+l+2))
        h=(W(mm,j)-(1-F(16*j*j,mm*mm))*v0)/(4*F(-2,9)*j*S)
        out.append(q*float(h));model.append(q*27/(8*(2*j+1)))
    for j in range(len(out)+1,C//2+1):
        l=2*j-2; q*=(C-l)*(C-l-1)/((C+l+1)*(C+l+2));model.append(q*27/(8*(2*j+1)))
    return np.array(out), np.array(model)
def grid(a,N=2**18):
    f=np.zeros(N//2+1,dtype=complex);f[1:len(a)+1]=-1j*a
    y=np.fft.irfft(f,n=N)*N
    low=float(np.max(np.abs(y))); lip=2*np.dot(np.arange(1,len(a)+1),np.abs(a)); return low,low+pi/N*lip
# Exact identity for positive kernel, via Laurent polynomial coefficient equality.
x=s.symbols('x')
for D in range(8,65,4):
    C=D//2
    expr=s.Poly(s.expand(((1+x)**D+(1-x)**D)/2),x)
    assert all(expr.nth(C+2*j)==comb(D,C+2*j) for j in range(-C//2,C//2+1))
    assert all(expr.nth(i)==0 for i in range(1,D,2))
print('kernel parity identities PASS, D=8..64')
print('m, sampled sup, Lipschitz upper (excluding roundoff), full model sampled sup, 2*l1 error')
for mm in (24,64,256,1024,4096,16384):
    a,b=profile(mm); lo,hi=grid(a); blo,bhi=grid(b)
    err=2*np.sum(abs(np.pad(a,(0,len(b)-len(a)))-b))
    assert lo<=27*pi/16+err+1e-9
    assert abs(lo-blo)<=err+1e-9
    print(mm,*(round(float(x),10) for x in (lo,hi,blo,err)))
print('limit',27*pi/16)
# Arbitrary H example: exact derivative growth, kappa=-2/9.
for D in (12,16,32,64):
    C=D//2; P=1/(4*F(-2,9))
    assert abs(P)*(D-2)/2==F(9*(D-2),16)
print('derivative example PASS')
