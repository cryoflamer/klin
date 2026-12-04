import sympy as S
s,v,r,w,A,B,C,E=S.symbols('s v r w A B C E', nonzero=True, real=True)
mu=B-4*E;nu=B+4*C;K=B+4*(C-E)
m=(s+v)/2;n=(s-v)/2;a=(r+w)/2;b=(r-w)/2
x=[m+a,n+b,m-a,n-b]
V=2*A*v-B*(x[0]**3+x[2]**3-x[1]**3-x[3]**3)/3-sum([C,E,C,E][i]*(x[i]-x[(i+1)%4])**3/3 for i in range(4))
assert S.expand(V-(2*A*v-K*v**3/6-B*v*s**2/2-B*s*r*w-v*(mu*r*r+nu*w*w)/2))==0
W=2*A*v-K*v**3/6-v*(mu*r*r+nu*w*w)/2+B*r*r*w*w/(2*v)
assert S.cancel(V.subs(s,-r*w/v)-W)==0
assert S.factor(S.diff(W,r)-r*(-v*mu+B*w*w/v))==0
assert S.factor(S.diff(W,w)-w*(-v*nu+B*r*r/v))==0
# reduce polynomial expressions by the two nonzero stationary branch conditions
red=lambda p:S.factor(S.rem(S.rem(S.together(p).as_numer_denom()[0],r*r-v*v*nu/B,r),w*w-v*v*mu/B,w)/S.together(p).as_numer_denom()[1])
assert red(S.diff(W,v)-(2*A-v*v*(K+3*mu*nu/B)/2))==0
H=S.hessian(W,[v,r,w]);detH=S.factor(H.det());assert red(detH-4*B**2*r*r*w*w/v*(K+3*mu*nu/B))==0
T=S.Matrix(x).jacobian([s,v,r,w]);assert T.det()**2==1
# Hill identity for any four nearest-neighbor generating functions.
ai=S.symbols('a0:4');di=S.symbols('d0:4');bi=S.symbols('b0:4',nonzero=True)
M=[S.Matrix([[-ai[i]/bi[i],-1/bi[i]],[bi[i]-di[i]*ai[i]/bi[i],-di[i]/bi[i]]]) for i in range(4)]
H0=S.zeros(4)
for i in range(4):
 j=(i+1)%4;H0[i,i]+=ai[i];H0[j,j]+=di[i];H0[i,j]+=bi[i];H0[j,i]+=bi[i]
assert S.cancel((2-S.trace(M[3]*M[2]*M[1]*M[0]))*S.prod(bi)+H0.det())==0
print('exact action, stationary equations, Hessian determinant, and four-step Hill identity: PASS')
print('det Hess action on mixed branch =',-4*B**3*r*r*w*w*(K+3*mu*nu/B))
print('sympy',S.__version__)
