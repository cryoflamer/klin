"""Exact checks of the projected leading boundary columns, MAG-035.
Run next to MAG-034-resummed-homological-model.py. SymPy QQ/Fraction.
The divergence proof is in the note, not inferred from these finite tests.
"""
from fractions import Fraction as Q
from math import comb, factorial
from functools import lru_cache
from pathlib import Path
@lru_cache(None)
def beta(l,i):
 D=4*l;c=2*l
 if i<4 or i>D-4 or i%2:return Q(0)
 return Q((i-2)*(D-i-2)*comb(D,i),(c-2)**2*comb(D,c))
@lru_cache(None)
def entry(k,l):
 d=k-l
 assert d>=0 and l>=2
 if d==0:return Q(1)
 p=Q(1)
 for h in range(2*d):p*=Q(2*k+1+2*h,2*(h+1)*12)
 return p*sum(comb(2*d,a)*beta(l,2*k-2*a) for a in range(2*d+1))
@lru_cache(None)
def scaled(k,d):return entry(k,k-d)*36**d*Q(factorial(k-d),factorial(k))**2
print('fixed-offset scaled entries (targets 1/(2d)!)')
for k in (16,32,64,128,256):
 print(k,[float(scaled(k,d)) for d in range(1,5)])
print('targets',[1/factorial(2*d) for d in range(1,5)])
src=Path(__file__).with_name('MAG-034-resummed-homological-model.py').read_text()
exec(src.split('for n in (8,12,16,24,32):')[0])
for l in (2,3,4,6):
 S=sum(QQ.convert(beta(l,i))*x**i*y**(4*l-i) for i in range(4,4*l-3,2))
 N=4*l+4
 T=mul(comp(S,a,b,N),rho,N)
 assert T.get((2*l,2*l))==1
 assert T.get((2*l+2,2*l+2))==QQ.convert(entry(l+1,l)),(l,T,entry(l+1,l))
print('4 direct chart checks PASS')
L=8; bseq={L:Q(1)}
for k in range(L+1,49):
 bseq[k]=-sum(scaled(k,k-l)*bseq[l] for l in range(L,k))
 assert bseq[k]*bseq[k-1]<0
 if k in (9,12,16,24,32,48):print('inverse',k,'scaled ratio',float(abs(bseq[k]/bseq[k-1])),'unscaled ratio',float(abs(bseq[k]/bseq[k-1])*Q(k*k,36)))
bound=Q(1,6)/(1-Q(16,5*6*7*8))
assert bound<Q(1,4)
print('limiting even-tail bound',bound,'margin',Q(1,2)-bound-Q(1,4))
