# 188. Exact nonlinear instability of the golden wedge

2026-12-04. PROVEN local Lyapunov instability at fixed energy, by direct iteration inequalities. Uses exact physical collision map 66–67 and functional form 03/11. No convergence of formal Hamiltonians or assumption of isolated fixed points. No new numerical experiment; no manuscript change or novelty claim.

## Physical conjugacy

Set t=sqrt((sqrt(5)-1)/2), alpha=arccos(-t²)/2, beta=pi-alpha. Use 67, uncentered u=t+x, P=y. The one-collision reflection-reduced map is
v=sqrt(2u²+2t²+2P/t)-u, P_new=-P+t(v²-u²).
In a neighborhood of (u,P)=(t,0), put r²=(u²+t²-P/t)/(2t²), r>0, T=u/t, X=r-1, Y=T-r. Then r_new²=(u²+t²+P/t)/(2t²)=1-r²+T², T_new=2r_new-T. Consequently F(X,Y)=(U,U-X-Y), U=f^-1(f(X+Y)-f(X)), f(X)=X+X²/2. This verifies directly the physical map of 03/11 without relying on the historical sign ambiguity. p=f(X), q=Y have dp wedge dq=(1/(4t^4)) du wedge dP, hence canonical up to a positive constant; origin is regular. Central orbit is alternating and physical: incoming horizontal u=t>0 at alpha, outgoing -t, incoming vertical velocity -t cot alpha, outgoing +t cot alpha. Impact height 1-(t²+t² cot² alpha)/2>0, both wall distances from vertex positive; flight to opposite wall has positive time 2t cot alpha, and no earlier collision (signed distances are quadratic concave with positive interior on the segment for these inward normals). By continuity a sufficiently small chart around the central orbit has this regular alternating branch. One F iteration is one collision with mirror identification, F² is physical two-collision return and F⁴ is four-collision return.

## Exact axes and factorization

F(X,0)=(0,-X), F(0,Y)=(Y,0) on regular inverse branch. Therefore G=F⁴ fixes both axes pointwise in p,q. det DG=1 exactly. On p=0 the derivative of G2 along the axis equals 1 and that of G1 along axis is 0; consequently partial_p G1=1 there. Similarly partial_q G2=1 on q=0. Analytic divisibility then gives
G1=p+p² q a(p,q), G2=q-p q² b(p,q).
The leading cubic jet of 03 gives a(0)=b(0)=4 for f=X+X²/2, unchanged at cubic order under p=f(X)=X+O(X²). It can also be obtained by expanding U=sqrt(1+2Y+2XY+Y²)-1=Y+XY-XY²+O(4) four times; no quadratic term in G. Thus a,b are positive and bounded above and below on a sufficiently small closed square [0,delta]². Choose delta so p q b<=1/2 on it.

## Direct proof

Take any p0,q0>0 as small as desired. As long as iterates remain in the square, p increases strictly and q decreases strictly while staying positive. Assume they all stay there. Then
1/q_(n+1)-1/q_n = p_n b(p_n,q_n)/(1-p_n q_n b(p_n,q_n)) <= 2 delta max b = C.
Hence q_n >= 1/(1/q0+C n) and sum q_n diverges. But
p_(n+1)-p_n >= p0² (min a) q_n,
so p_n cannot stay bounded. Contradiction. Every such starting point eventually exits the fixed square, with escape in increasing p. This establishes Lyapunov instability of G and therefore F² and the physical central periodic orbit, not just linear instability. All iterations until exit are on the physical chart (choose square and one-step image within regular branch). No conclusion about subsequent global trajectories, chaos or escape to infinity. This argument applies also to any analytic regular F_f at k=1 with f'(0)=1, h2>0, where h=1/f' and a(0)=b(0)=4h2; h2<0 gives reversed roles of p,q and the same instability argument. In particular f=sin X has h2=1/2: local instability of the symmetric equal-radius lens at its 1:4 reduced resonance, provided the regular physical branch as in 11. No need to assume a generic fixed-point theorem at a nonisolated fixed point.

## Exact generating function

For G in mixed coordinates p,q' (use q as momentum for this convention), W defined by q=q'+W_p, p'=p+W_q' is analytic since DG(0)=Id. On both axes the exact displacement vanishes, so grad W=0 there. With W(0)=0, W=p²(q')² U(p,q'), U(0)=2 by the cubic jet. Thus it is nonnegative locally but has no strict extremum. This is fundamentally different from the sign-definite sextic of 187. Direct escape proof above avoids any issue of nonisolated fixed points in applying Simó 1982.

Next: tilted wedge on tr D(F²)=-2 curve, distinguish Jordan case from golden intersection, use four-collision action and mixed generating function reduction. 
