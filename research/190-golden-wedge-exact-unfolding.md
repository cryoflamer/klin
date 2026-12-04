# 190. Exact local unfolding of the golden wedge four-collision families

2026-12-04. PROVEN exact local classification of alternating four-collision orbits and linear stability of noncentral isolated cycles near golden geometry. VERIFIED symbolic algebra and independent numerical physical trace. Continuation of 188–189. No manuscript changes or novelty claim.

## Exact action and reduction

Use 66/189, A=A1-A2, B=B1-B2, C=C1, E=C2, K=B+4(C-E), mu=B-4E, nu=B+4C. Near golden t=sqrt((sqrt(5)-1)/2), B=-2t, C=t/2, E=-t/2, K=2t, A>0. mu,nu are local independent geometry coordinates by transverse intersection in 11 (each is regular defining function; can also differentiate explicit trigonometric functions). All conclusions on sufficiently small neighborhood with B<0,C>0,E<0,K>0,A>0, physical alternating branch regular by 188.

Parametrize incoming horizontal velocities by
x1=m+a, x2=n+b, x3=m-a, x4=n-b,
s=m+n, v=m-n, r=a+b, w=a-b.
The cyclic sum of the four exact collision generating functions is
V=2Av-Kv³/6-Bv s²/2-B s r w-v(mu r²+nu w²)/2.
Stationarity exactly means matching momentum between collisions, with the fixed physical reflection signs; no new time or action normalization. v near 2t>0, B nonzero. Solve V_s=0: s=-rw/v. Reduced exact action
W=2Av-Kv³/6-v(mu r²+nu w²)/2+B r²w²/(2v).
Equations W_r=r(-v mu+B w²/v)=0, W_w=w(-v nu+B r²/v)=0. All local solutions are thus:

* r=w=0: central orbit, v²=4A/K, s=0.
* r!=0,w=0: mu=0; v²=4A/K; arbitrary small r; first family of 189. w!=0,r=0 similarly nu=0. At intersection both axes; no mixed solutions there.
* r w!=0: necessarily r²=v² nu/B, w²=v² mu/B, v²=4A/(K+3mu nu/B), s=-rw/v. Near golden both ratios positive iff mu<0 and nu<0. For these parameters there are four sign choices, paired by a cyclic shift of two hits (r,w)->(-r,-w), i.e. two distinct physical four-collision cycles. Distinct because only the two section points per cycle with incoming velocity near +t can be identified by two-hit return. Nonzero (r,w) precludes period two. All formulas exact. At the resonance axes families persist, but for generic off-axis parameters there are no other sufficiently near alternating four-collision cycles. This does not classify longer periods or remote orbits. Physical admissibility locally follows from continuous dependence of first-hit branch at golden central orbit; independent trace below checks specific examples.

## Monodromy

Central U=M2 M1, tr DU=-2+delta, delta=-mu nu/(4CE), per 189. Thus central is linearly elliptic in same-sign sectors and hyperbolic in opposite-sign sectors sufficiently near golden, with tr D(U²)=2-4delta+delta². Exact resonance axes unstable by 188–189. No nonlinear stability claim off axes from linear ellipticity alone.

Mixed branch: Hessian of cyclic action in velocity variables has determinant -4B³ r² w²(K+3mu nu/B). Derive by eliminating s (H_ss=-Bv), then using W_rr=W_ww=0, W_rw=2B rw/v, W_vr=-2mu r,W_vw=-2nu w,W_vv=-Kv+B r²w²/v³. Linear coordinate determinant has absolute value 1. For each generating function write a_i=S_uu, d_i=S_vv, b_i=S_uv=2C_i(x_i-x_next). Jacobian [[-a_i/b_i,-1/b_i],[b_i-d_i a_i/b_i,-d_i/b_i]]. Exact four-step Hill identity (verified by polynomial multiplication in derive.py):
(2-tr D U²) product(b_i) = -det Hess V.
Here product=16 C² E²(v²-w²)(v²-r²), positive on regular local orbit. Consequently
2-tr D U² = -B³ mu nu (K+3mu nu/B)/(64 C³ E³).
This is strictly negative near golden in the mixed branch, so both cycles hyperbolic. As mu,nu tend to 0 within negative sector the ratio of satellite trace excess to central trace defect tends to 4. Both are evaluated for four-hit return. Proof: central defect ~4mu nu/t², satellite excess ~16mu nu/t². No limiting ratio along axes where both vanish. This is an exact local result, not a separatrix connection theorem.

## Leading reduced action (not an exact Hamiltonian)

Solve W_v=0 near v0=sqrt(4A/K) by IFT (W_vv=-Kv0 at r=w=0). Assign weights 1 to r,w and 2 to mu,nu. Subtract the geometry-dependent central action. The leading degree-four polynomial is -t(mu r²+nu w²)-r² w²/2, with weighted remainder >=6. Indeed v-v0 starts at weight4, parameters near golden are analytic in mu,nu. In this action polynomial, negative-negative sector contains a strict local minimum at origin and four saddles, positive-positive contains a strict maximum with no satellites, mixed sectors have saddle at origin. This is a stationary action classification; it is NOT the exact mixed generating function of the phase map or a claim of actual invariant separatrices. To establish nonlinear central stability or actual islands, compute the detuned Birkhoff/near-identity normal form in physical canonical phase variables and apply invariant-curve theorem. Exact hyperbolic cycles do have local stable and unstable manifolds, but global connections/splitting remain open.

## Independent physical check

Python3.13.5, NumPy2.3.5, SciPy1.17.0, SymPy1.14.0, float64. Five geometries from solving mu,nu=(-.01,-.01),(-.01,-.02),(.01,.01),(-.01,.01),(.01,-.01), initialized at golden. Geometry residual <1e-11. Exact formulas evaluated, then initial ray reconstructed from last collision, independent first positive ballistic hit among both walls, vector specular reflection. All 52 hits (central four-hit sequence at each of five geometries, eight satellite section points counting cyclic shifts at two geometries) alternate. Max coordinate discrepancy 7.771561172376096e-16; max physical closure6.661338147750939e-16; min flight .5492415680867226. Analytic tangent products compare mixed trace formula within1e-12. Central four-hit trace for negative-negative symmetric geometry 1.9993542348192501, satellite 2.0026156691246424; asymmetric negative-negative central 1.9987102447859777, satellites 2.005256531329037. Both positive central1.999351422546713, mixed central2.0006466360538164 and2.000646636053816. All actual geometry, orbit, trace, determinant and closure values in check.json. No random sampling. Reproduce cd research/scripts/190; python derive.py; python check.py. Source and output saved with checksums. No interval certification of numerical tests needed for algebraic local result. Next finite question: prove nonlinear stability of detuned central elliptic sectors and determine local separatrix geometry; no need to repeat exact period-four classification.
