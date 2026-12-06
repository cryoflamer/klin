"""Exact local response to b_m, m=8,12,..., in the MAG-019 gauge.
Run python MAG-021-local-sensitivity.py 8 (or any tested m through 64).
The retained MAG-019 script must be next to this file.
"""
import sys
from pathlib import Path
m=int(sys.argv[1]) if len(sys.argv)>1 else 8
assert m>=8 and m%4==0
src=Path(__file__).with_name("MAG-019-physical-profiles.py").read_text().split("\nq=u\nfor n in range(2,7)")[0]
sys.argv=['base',str(m+4),'zero']
src=src.replace("L=root(1-QQ(2,3)*(u+v)-QQ(1,3)*(u-v)**2,N);B=root(1-QQ(2,3)*u-QQ(1,3)*u*u,N)","L=root(1-QQ(2,3)*(u+v)-QQ(1,3)*(u-v)**2,6);B=root(1-QQ(2,3)*u-QQ(1,3)*u*u,6)").replace("w=tr(QQ(3,2)*(B*X-A*L),N)","w=tr(QQ(3,2)*(B*X-A*L),6)").replace("wp.append(mul(wp[-1],w,N))","wp.append(mul(wp[-1],w,min(N,j+5)))")
exec(src)
q=u
for n in range(2,6):q+=fit(q,n)
q=tr(q,5)
# Linearized residual; only the five lowest homogeneous components matter.
b=mono(q,5); S=tr(q+sw(q),5);z=S
for _ in range(5):z=tr(S-(uni(b,z,5)-z),5)
bp=uni([i*b[i] for i in range(1,6)],z,4)
L0=root(1-QQ(2,3)*u-QQ(1,3)*u*u,5)
J=tr(L0*sum(i*b[i]*u**(i-1) for i in range(1,6)),4)
Jp=uni(mono(J.diff(u),3),z,3)
coef=mul(Jp,inv(bp,3),3)
Lz=uni(mono(L0,4),z,4)
zp=[R.one]
for i in range(1,m+4):zp.append(mul(zp[-1],z,min(m+2,i+5)))
def lin(p,n):
 p=tr(p,n+1); db=mono(p,n+1)
 a=tr(p.diff(u)*sw(q.diff(u))+q.diff(u)*sw(p.diff(u))-p.diff(v)*sw(q.diff(v))-q.diff(v)*sw(p.diff(v)),n)
 dz=tr(p+sw(p)-sum(db[i]*zp[i] for i in range(n+1)),n)
 dbp=tr(sum(i*db[i]*zp[i-1] for i in range(1,n+2)),n)
 return tr(L*a-coef*dz-Lz*dbp,n)
def dfit(p,n):return combine(solve(mat(n),-vec(hom(lin(p,n-1),n-1),n-1)),bs(n))
n=m+1
cand=[]
for p in ker(n-2):
 pp=p+dfit(p,n-1);assert not lin(pp,n-2);cand.append(pp)
cand+=ker(n-1)+bs(n)
M=s.Matrix.hstack(*[vec(hom(lin(p,n-1),n-1),n-1) for p in cand]);M=M.col_join(s.Matrix([[p.get((m,0),0) for p in cand]]))
sol=solve(M,s.zeros(n,1).col_join(s.Matrix([1])))
# Keep the higher-degree tails of the geometric basis, as in MAG-019.
p=combine(sol,cand);assert p.get((m,0),0)==1 and not lin(p,m)
p+=dfit(p,m+2);assert not lin(p,m+1)
n=m+3;E=hom(lin(p,n-1),n-1);p+=E.get((n-2,1),0)/(n*(n-1))*u**n
E=hom(lin(p,n-1),n-1);H=R.from_dict({(j+1,i+1):-4*c/((i+1)*(j+1)) for (i,j),c in E.items() if i%2 and j%2});assert H==sw(H) and all(i>=4 and j>=4 for i,j in H)
D=m+4;I=list(range(4,D//2+1,2));c=I[-1];bweights={i:QQ((i-2)*(D-2-i)*comb(D,i),(c-2)*(D-2-c)*comb(D,c)) for i in I};rr={i:H.get((i,D-i),0)/bweights[i] for i in I};gg=[rr[i+2]-rr[i] for i in I[:-1]]
print('m',m,'gaps',gg,'central',gg[-1],float(gg[-1]),flush=True)
print('normalized',float(gg[-1]/(m*m*comb(D,c))),flush=True)
if m==8:assert gg[-1]==QQ(14533344,14171760)
if m==12:assert gg==[QQ(787836191682355200,284432891904000),-QQ(1447658535162470400,511979205427200)]
