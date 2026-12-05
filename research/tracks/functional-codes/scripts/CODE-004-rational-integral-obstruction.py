import sympy as s
print(s.__version__)
a,c,k,b=s.symbols('a c k b',nonzero=True)
D=2-k+k*c*c-a*a
print('wedge disc:',s.factor(s.discriminant(D,a)))
P=-a*a+(b-2*s.I)*a+1;Q=-a*a+(b+2*s.I)*a+1
print('lens discs:',s.factor(s.discriminant(P,a)),s.factor(s.discriminant(Q,a)))
print('lens resultant:',s.factor(s.resultant(P,Q,a)))
# T I2 T I2, composition right to left
w=lambda a,c:(-a,c);i=lambda a,c:(a,2*a-c)
l=lambda a,c:(-1/a,c);j=lambda a,c:(a,a*a/c)
print('wedge T I2 T I2:',w(*i(*w(*i(a,c)))))
print('lens T I2 T I2:',tuple(s.simplify(x) for x in l(*j(*l(*j(a,c))))))
