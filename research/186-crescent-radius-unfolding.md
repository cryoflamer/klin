# 186. Radius-ratio unfolding of the degenerate crescent resonance

2026-12-04. PROVEN exact quartic coefficient for physical circular crescents on central 1:3 resonance; weighted leading unfolding and local branch asymptotics. VERIFIED exact rational symbolic calculation and independent 80-decimal tests. Continues 185. No manuscript changes or priority claim.

Normalize R1=1, R2=eta>0. Centered collision step: b=y-D sin(x)/2, X=x+h_i asin(b/R_i), Y=b-D sin(X)/2, h1=-2,h2=2. F=M2 M1. Resonant positive root D0(eta)=(eta-1+sqrt((eta-1)^2+3eta))/2. Set t=eta-D0; D0=3t/(1-4t), eta=4t(1-t)/(1-4t). Strict circle intersection and positive radii require (11-sqrt(105))/8<t<1/4. Work on regular alternating branch, locally lifted angles.

L=DF(0) at D0, trace -1, determinant one, L³=Id. Define B=-L21 x²+(L11-L22)xy+L12 y², invariant under L, symmetric matrix determinant 3/4, L12=(4t²-2t+1)/(2t(1-t))>0. Thus B positive definite. Exact composition of six cubic Taylor jets over Q(t), integration of displacement and polynomial identity assert in derive.py give F³=id+X_H4+O(norm(z)^5), with
H4=[(4t²-8t+1)/(32t(t-1))] B² = [(eta-1)/(8eta)] B².
Under a linear symplectic normalization B=(sqrt(3)/2)(Q²+P²), H4=3(eta-1)/(32eta) rho^4. Vanishes iff eta=1 on physical resonance family. R2=2 control y³ coefficient 7/4 agrees with 185. Derivative of normalized coefficient at equality 3/32.

## Weighted unfolding

epsilon=eta-1, d=D-D0(eta), smooth symplectic normalization agreeing at eta=1 with Q=x/2,P=2y-x. Weights 1 for Q,P, 2 for epsilon, 4 for d. Leading generator:
H=6d rho²+(3epsilon/32)rho^4+c rho^6(sin(6theta)-3), c=3sqrt(3)/128.
Displacement remainder weighted degree >=7 follows from analyticity, oddness, exact linear third iterate identity on resonance, exact quartic coefficient, and quintic jet of 185. Not an exact Hamiltonian flow or convergent logarithm.

u=rho²>0, sigma=sin(6theta)=+1 or -1, cos(6theta)=0. Stationarity gives d=-epsilon u/32+c(3-sigma)u²/2. Radial and tangential Hessian eigenvalues are (3/4)epsilon u-24c(3-sigma)u² and -36c sigma u², mixed term zero. Their product gives leading trace defect of corresponding exact orbits. For epsilon<=0 positive roots only at d>0; sigma=+1 elliptic, sigma=-1 hyperbolic. For epsilon>0 truncated curves have minima at u_fold=epsilon/[32c(3-sigma)], d_fold=-epsilon²/[2048c(3-sigma)]. Between corresponding minimum and zero two positive roots; for d>0 one. Outer branch sigma=+1 elliptic, sigma=-1 hyperbolic; inner branch reverses signs. Exact fold locus and transversality not established. Nondegenerate scaled stationary points persist by IFT for epsilon=E lambda²,d=Delta lambda^4,z=lambda Z, small lambda, and are minimal period 3 because L has no eigenvalue 1. Six directions per sign, do not count these as six independent cycles (cyclic shifts and inversion).

## Independent exact-map test

For a=x on Fix J1 use y=(1+D/2)sin a, w=F²z, condition wy+(D/2-eta)sin wx=0. Opposite family uses -J1,-J2 (oddness): y=D sin a/2, wy+D sin wx/2=0. Both imply F³z=z by 184. epsilon=e a², B_sigma=2+sigma sqrt(3) (scalar), rho²=B_sigma a²+O(a^4), sin(6theta) tends to sigma. Predictions:
d/a^4 -> -e B_sigma/32+c(3-sigma)B_sigma²/2;
(2-tr D F³)/a^8 -> [(3/4)e B_sigma-24c(3-sigma)B_sigma²] [-36c sigma B_sigma²].
At equality plus recovers 185, minus hyperbolic. check.py independently solves scalar symmetry equation for d, using asymptotic estimate only as starting guess; exact composition and analytic derivative at fixed eta and D in mpmath 80 decimals. a=.001,.0001, e=-4,0,4,32 and both signs, 16 rows. Closure and determinant errors <1e-65. At .0001 plus e=32 trace defect/a^8=-1270.742564 vs -1270.744117; minus e=4 +.0549857100 vs +.0549857121. No new independent ray tracing; local physical branch follows by openness near regular axial orbit, no explicit radius bound or interval certification. Numerical agreement not proof of exact fold locations. Python3.13.5, SymPy1.14.0, mpmath1.3.0. Reproduce in research/scripts/186: python derive.py; python check.py. Source, exact stdout and full 40-digit decimal records saved; no randomness. Next optional exact fold curves or nonlinear stability at equal radii. Radius-ratio question resolved.
