# 189. Exact periodic curves and nonlinear instability of tilted resonant wedges

2026-12-04. PROVEN local instability on both regular nonsemisimple resonance branches tr DU=-2; exact nonisolated four-collision families. VERIFIED symbolic identities. Extends 188. No numerical continuation or novelty claim. All statements at fixed energy on the physically alternating branch. No manuscript change.

## Two resonance branches from collision action

Use notation of 66: A_i=cot eta_i, B_i=cot(2 eta_i), C_i=1/(8 sin³ eta_i cos eta_i), nonvertical walls i=1,2. Incoming horizontal velocity u_i and outgoing u_(i+1) with momentum P=-horizontal apex coordinate. Exact collision action S_i(u,v)=A_i(u-v)-B_i(u³-v³)/3-C_i(u-v)³/3. Hence incoming P=-A_i+B_i u²+C_i(u-v)² and outgoing P'=-A_i+B_i v²+C_i(u-v)². Assume a regular physical central two-hit orbit u,-u (u>0), P*= -A_i+(B_i+4C_i)u² independent of i. Reflection signs are -,+ respectively. Put DeltaB=B1-B2.

Use the linear coordinates (delta u,delta P/u), with constant symplectic scale. At each hit, sign s_i=+1,-1, the normalized generating Hessian diagonal a_i=s_i(-2B_i-4C_i), cross b_i=s_i 4C_i. Thus derivative M_i=[[-a_i/b_i,-1/b_i],[b_i-a_i²/b_i,-a_i/b_i]]. For U=M2 M1 and L=DU(central), determinant one. Direct multiplication gives
tr L+2=-(DeltaB+4C1)(DeltaB-4C2)/(4C1 C2).
The two curves of 11 (here expressed without trigonometric cancellation) are exactly DeltaB=4C2 or DeltaB=-4C1. On first curve L12=(C1+C2)/(4C1 C2), on second L12 is its negative in the normalized coordinates. If C1+C2!=0, L is nonsemisimple with eigenvalues -1,-1 and D(U²)=Id-2(L+Id) has nonzero upper-right entry. This is not by itself a proof of nonlinear instability.

## Exact four-collision orbits on each branch

First branch DeltaB=4C2: the horizontal velocities of four successive incoming segments are
u+a, -u+a, u-a, -u-a.
The corresponding initial P=P*+B1(2u a+a²). Substitution in the two expressions for momenta above shows exact matching at every collision, since B1=B2+4C2 and central P* agrees. Second branch DeltaB=-4C1: velocities
u+a, -u-a, u-a, -u+a,
initial P=P*+B2(2u a+a²), exact matching by B2=B1+4C1. The four-hit orbit is closed exactly, not a formal Taylor family. For sufficiently small a, all collision square-root signs are correct and the first-hit ordering persists by regularity of the assumed central orbit. At nonzero a the physical minimal collision period is four (after two hits the horizontal velocity differs by 2a); at a=0 period two. At the golden symmetric intersection both families occur; tangents in coordinates of 67 are P=+/-2t² x, matching the zero directions of H4. In the generic Jordan case there is one curve supplied by the above construction (no claim that all other periodic curves have been classified).

## Exact instability proof for nonsemisimple branches

Flatten the fixed curve of G=U² by the canonical shear x=u_current-u, y=P-P_curve(x), so G(x,0)=(x,0). In these coordinates upper-right derivative at origin is unchanged from physical (u,P), i.e. +/- (C1+C2)/(2u C1 C2), nonzero when C1+C2!=0. Area preservation on y=0 forces partial_y G2=1. Analytic divisibility gives the exact form
G1=x+y A(x,y), G2=y+y² B(x,y),
where A(0,0)!=0. In a sufficiently small fixed square, A has fixed sign and |A|>=c>0, |B|<=M and |y B|<=1/2. Take x0=0 and arbitrarily small y0 with sign chosen so y0 A>0. As long as the orbit remains in the square, y keeps its sign, x increases, and
1/|y_(n+1)|-1/|y_n| <= 2M.
If all iterates remained there, |y_n|>=1/(|y0|^-1+2Mn), so sum |y_n| diverges, whereas x_(n+1)-x_n>=c |y_n|. Contradiction. Therefore every such initial state exits the fixed square. This proves Lyapunov instability for G, U and the central physical orbit. No general claim that a Jordan matrix alone implies nonlinear instability: the exact fixed curve is essential. The proof covers arbitrary regular physical nonvertical wedge geometries on these two resonance branches with C1+C2!=0, not only an example. The symmetric golden intersection was proved separately in 188 because A(0,0)=0 there.

## Genuinely one-sided tilted wedge

Take t=tan(beta-alpha) in (0,1), alpha=atan(t³), beta=atan(t/(1-t²)), both acute. Then cot alpha=1/t³, cot beta=(1-t²)/t. Direct trigonometric identities give DeltaB=4C2. The central solution has
u²=2t^6/[(1+t²)²(t^4-t²+1)],
impact heights h1=t²/(1+t²), h2=1-t^4/(1+t²)².
Both strictly positive and below 1. Incoming vertical velocities at alpha and beta are -u cot alpha and +u cot beta respectively, outgoing reversed vertical signs; horizontal velocities flip. Flight time T=u(cot alpha-cot beta)>0 in each direction. Momentum consistency ensures the two reconstructed impact points are on the same ballistic segments (horizontal apex and energy conserved), so endpoints are linked at this time. Signed lower-wall distance along flight is concave (inward normal vertical component positive); upper-wall distance is convex. For lower-to-upper flight the upper distance has negative derivative at arrival and hence decreases monotonically before arrival; for upper-to-lower the upper distance starts at zero with positive derivative and increases. The lower distance is strictly positive between the two endpoints by concavity. All flights are therefore first physical hits, away from grazing and corners. For each fixed t a sufficiently small neighborhood has regular alternating branch; no uniform neighborhood at t->0 or1 is claimed. C1,C2>0, so the Jordan instability proof applies to this entire family. Mirror reflection covers both obtuse angles. Other resonance orders, vertical limiting walls, and nonregular/extra-collision central branches are excluded.

## Generating function and interpretation

After flattening, the mixed identity-subtracted generating function W(x,y') is constant on the fixed axis, its gradient vanishes there, and W=(y')² V(x,y'), V(0,0)=A(0,0)/2!=0. It has no strict extremum, in contrast to the sign-definite H4 or H6 of the crescent in 187. The direct proof does not need the necessity direction of Simó (the theorem 1.3, printed p.186, was rechecked in original PDF). At the golden intersection W=p²(q')² U instead (188): two fixed curves and cubic drift, vs one fixed curve and nonzero linear shear here. Distinguish physical two-hit return resonance 1:2 from the one-hit symmetry-reduced 1:4 at the golden wedge. Neither instability result proves global chaotic dynamics or escape from the physical billiard.

## Reproduction

Exact identities verified in SymPy 1.14.0 via research/scripts/189/verify.py: trace factorization, off-diagonal coefficient, all four matching momenta on each branch, acute geometry u² and heights. Run python research/scripts/189/verify.py; output verify.txt. No random or numeric state; no new ray simulation, physical branch argued analytically above. Initial exploratory calculation of the four-point cyclic action showed its cubic gradient vanishes on the linear kernel, motivating the exact family; final proof uses explicit momentum matching instead of attempting a quartic approximation. No priority audit of the exact physical families or instability performed here. Current requested golden and tilted exact-resonance questions resolved on the stated branches. Potential follow-up: unfold exact periodic curves off resonance, classify local stable islands and compare with 186, without repeating the completed stability proof.
