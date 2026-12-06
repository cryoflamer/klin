"""Joint leading-column model: exact full diagonal and even projection tests.
Run beside MAG-034-resummed-homological-model.py.
The analytic inversion theorem is proved in the MAG-036 note.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import comb

def binom(a,n):
    b=F(1)
    for j in range(n):b*=F(a-j,j+1)
    return b

def coef(l,i):
    # unprojected S_{2l}, remove both axis terms
    return (i-2)*(2*l-i-2)*comb(2*l,i) if 0<i<2*l else 0

@lru_cache(None)
def full(k,l):
    if k<l:return F(0)
    d=k-l
    return binom(-F(k+1,2),d)*sum(comb(d,p)*coef(l,k-2*p) for p in range(d+1) if 0<=k-2*p<=2*l)/12**d

@lru_cache(None)
def endpoint(k,l):
    return sum(full(j,l)*binom(F(j,2),k-j)/F(4**j*24**(k-j)) for j in range(l,k+1))

for l in range(4,65):
    assert endpoint(l,l)==F((l-2)**2*comb(2*l,l),4**l)
    assert full(l,l)==(l-2)**2*comb(2*l,l)
    if l%2:
        near=coef(l,l-1)
        assert full(l+1,l)/near==-F(l+2,12)
print('61 diagonal identities + 30 free-column checks PASS')
# Exact solve s(w^2)=w^16, all even D=2l used, through w^64.
m=8;N=64;g={}
for k in range(4,N+1):
    g[k]=(F(k==2*m)-sum(full(k,l)*g[l] for l in range(4,k)))/full(k,k)
    assert sum(full(k,l)*g[l] for l in range(4,k+1))==F(k==2*m)
    assert sum(endpoint(k,l)*g[l] for l in range(4,k+1))==(binom(F(m),k-2*m)/F(4**(2*m)*24**(k-2*m)) if k>=2*m else 0)
for k in (16,17,18,20,24,32,48,64):
    print('D',2*k,'g',float(g[k]),'root',float(abs(g[k]))**(1/(2*k)))
# Check direct chart coefficients independently, using MAG-034 low inverse chart.
from pathlib import Path
src=Path(__file__).with_name('MAG-034-resummed-homological-model.py').read_text()
exec(src.split('for n in (8,12,16,24,32):')[0])
for l in (4,5,6,7,8,9):
    S=sum(coef(l,i)*x**i*y**(2*l-i) for i in range(1,2*l))
    N=2*l+6;T=mul(comp(S,a,b,N),rho,N)
    for k in range(l,l+4):
        assert T.get((k,k),0)==QQ.convert(full(k,l)),(k,l)
    Seven=R.from_dict({(i,j):c for (i,j),c in S.items() if i%2==j%2==0})
    Teven=mul(comp(Seven,a,b,N),rho,N)
    for k in range(l,l+4):
        assert Teven.get((k,k),0)==(QQ.convert(full(k,l)) if k%2==0 else 0)
print('24 full diagonal + 24 even projection direct chart checks PASS')
