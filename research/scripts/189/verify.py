import sympy as s
A1,A2,B1,B2,C1,C2,u,a=s.symbols('A1 A2 B1 B2 C1 C2 u a', nonzero=True)
B=B1-B2
# Matrices act on (du,dP/u).
def M(b,c,sign):
    h=sign*(-2*b-4*c);j=sign*4*c
    return s.Matrix([[-h/j,-1/j],[j-h*h/j,-h/j]])
L=M(B2,C2,-1)*M(B1,C1,1)
assert s.factor(s.trace(L)+2+(B+4*C1)*(B-4*C2)/(4*C1*C2))==0
assert s.factor(L[0,1].subs(B1,B2+4*C2)-(C1+C2)/(4*C1*C2))==0
assert s.factor(L[0,1].subs(B1,B2-4*C1)+(C1+C2)/(4*C1*C2))==0
# P at incoming/outgoing endpoints from action derivatives.
# Use P* consistency to eliminate A2.
A2sub=A1+(B2+4*C2-B1-4*C1)*u*u
for name,ks,sub in [('B1-B2=4C2',[1,1,-1,-1],{B1:B2+4*C2}),('B1-B2=-4C1',[1,-1,-1,1],{B1:B2-4*C1})]:
    vs=[(-1)**i*u+ks[i]*a for i in range(4)]
    incoming=[];outgoing=[]
    for i in range(4):
        q,v=vs[i],vs[(i+1)%4]; A,b,c=[(A1,B1,C1),(A2,B2,C2)][i%2]
        incoming.append(-A+b*q*q+c*(q-v)**2)
        outgoing.append(-A+b*v*v+c*(q-v)**2)
    assert all(s.factor((outgoing[i]-incoming[(i+1)%4]).subs(A2,A2sub).subs(sub))==0 for i in range(4))
    print(name,'exact 4-hit family verified',s.factor(incoming[0].subs(sub)))
# Same-side acute family, t=tan(beta-alpha).
t=s.symbols('t', positive=True); A=s.Matrix([1/t**3,(1-t*t)/t]); B=[(x*x-1)/(2*x) for x in A]; C=[(1+x*x)**2/(8*x) for x in A]
assert s.factor(B[0]-B[1]-4*C[1])==0
u2=s.factor((A[0]-A[1])/(4*C[0]+B[0]-4*C[1]-B[1])); assert s.factor(u2-2*t**6/((1+t*t)**2*(t**4-t*t+1)))==0
heights=[s.factor(1-u2*(1+x*x)/2) for x in A]
assert s.factor(heights[0]-t*t/(1+t*t))==0
assert s.factor(heights[1]-(1-t**4/(1+t*t)**2))==0
print('acute u²=',u2,'heights=',heights)
print('sympy',s.__version__)
