import sympy as s
from sympy.polys.rings import ring
R,q,p=ring('q,p',s.QQ.algebraic_field(s.sqrt(3)))
rt=R.domain.from_sympy(s.sqrt(3)); half=R.domain.convert(s.Rational(1,2)); z=[q,p]
def tr(f,n=6):return R.from_dict({m:c for m,c in f.items() if sum(m)<=n})
def hom(f,n):return R.from_dict({m:c for m,c in f.items() if sum(m)==n})
def compose(f,w,n=5):
    out=R.zero
    for (i,j),c in f.items():out+=tr(c*tr(w[0]**i,n)*tr(w[1]**j,n),n)
    return tr(out,n)
def comp(v,w,n=5):return [compose(f,w,n) for f in v]
def pb(f,g):return f.diff(q)*g.diff(p)-f.diff(p)*g.diff(q)
def pull(f,K,n=6):
    out=f; term=f
    for j in range(1,n):
        term=tr(pb(term,K),n)/j
        if not term:break
        out+=term
    return tr(out,n)
def flow(K,n=5):return [pull(f,K,n) for f in z]
def integ(f,k):
    return R.from_dict({tuple(m[i]+int(i==k) for i in range(2)):c/(m[k]+1) for m,c in f.items()})
def ham(v):
    h=integ(v[0],1);h+=integ(-v[1]-h.diff(q),0);assert h.diff(p)==v[0] and -h.diff(q)==v[1];return h
c=half;b=rt/2; rot=[c*q+b*p,-b*q+c*p];w=(1+c)*q+(1+c)*q*q/2+b*p
Q=-q+sum((tr(w**j,5)*R.domain.from_sympy(2*s.binomial(s.Rational(1,2),j)) for j in range(1,6)),R.zero)
P=tr(-p+(1+c)/(2*b)*(2*(Q-q)+Q*Q-q*q),5);F=[Q,P];G=z
for _ in range(6):G=comp(F,G)
assert all(hom(G[j],2)==0 for j in range(2));G3=[hom(f,3) for f in G];G4=[hom(f,4) for f in G];G5=[hom(f,5) for f in G];H4=ham(G3);H5=ham(G4);H6=ham([G5[j]-sum((G3[j].diff(z[k])*G3[k] for k in range(2)),R.zero)/2 for j in range(2)])
print('H4',H4.as_expr());print('H5',H5.as_expr());print('H6',H6.as_expr());K3=p*(p*p-3*q*q)/16;F1=comp(flow(-K3),comp(F,flow(K3)));assert all(hom(f,2)==0 for f in F1);HH=pull(H4+H5+H6,K3);assert hom(HH,5)==0
# determine K4 to normalize degree 3 of single step: inverse rotation times cubic vector is Hamiltonian
Rinv=[c*q-b*p,b*q+c*p];V=comp(Rinv,[hom(f,3) for f in F1]);h4=ham(V);print('single h4',h4.as_expr())
# conjugated map has cubic generator h4+K4-K4(rot z), choose to remove noninvariant terms
avg=R.zero;rotj=z
for i in range(6):avg+=compose(h4,rotj,4)/6;rotj=comp(rot,rotj,4)
# solve by weighted average: (I-T)K=avg-h4
K4=R.zero;rotj=z
for j in range(6):K4+=j*compose(h4,rotj,4)/6;rotj=comp(rot,rotj,4)
assert h4+K4-compose(K4,rot,4)==avg
HH=pull(HH,K4);hh6=hom(HH,6);assert compose(hh6,rot,6)==hh6
print('K4',s.factor(K4.as_expr()));print('H6 normalized',s.factor(hh6.as_expr()))
a,b,c1=s.symbols('a b c');qq,pp=s.symbols('q p');pol=a*(qq*qq+pp*pp)**3+b*(qq**6-15*qq**4*pp**2+15*qq**2*pp**4-pp**6)+c1*(6*qq**5*pp-20*qq**3*pp**3+6*qq*pp**5)
print('coeff',s.solve(s.Poly(hh6.as_expr()-pol,qq,pp).coeffs(),[a,b,c1]))
