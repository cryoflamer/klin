# 202. Exact complex-time strip of the leading crescent heteroclinic

2026-12-04. PROVEN complex-time analyticity strip and algebraic singularity of the primary heteroclinic of the leading Hamiltonian (196), with numerical values independently checked by quadrature. CONJECTURE only for the corresponding exponential scale of exact-map splitting. Continues 201. No manuscript changes or priority claim.

## Exact reduction

In scaled canonical coordinates use h=-6u+xi*u²-(3-sin(6theta))*u³, u=q²+p², X_h=(h_p,-h_q). At xi=xi_* of 196 the saddle radii squared a,b obey equal energies E=-3a+a³=-3b+2b³, xi=3/a+3a=3/b+6b. The relevant z=b/a solves 2z³-6z²+3z-1=0 and a²=(z-1)/(z(2z-1)). Since u_dot=2 h_theta=12u³ cos(6theta),
u_dot²=144[u^6-(E+6u-xi*u²+3u³)²]
=-144(2u³-xi*u²+6u+E)(4u³-xi*u²+6u+E)
=1152(u-a)²(u-b)²(A-u)(u-B),
A=xi/2-2a, B=xi/4-2b.
The last identity follows by factoring the cubics at their double roots. 0<B<a<b<A, e.g. bound the unique z root by 2.47568<z<2.47569 via the polynomial, substitute in the positive radical formula for a and the remaining algebraic expressions. Use the increasing radial direction (reverse time if needed for the primary arc of 201); changing time sign leaves the strip width unchanged. On a<u<b, u_dot=24 sqrt(2)(u-a)(b-u)sqrt((A-u)(u-B)).

Put w=sqrt((u-B)/(A-u)), w_a=sqrt((a-B)/(A-a)), w_b=sqrt((b-B)/(A-b)), u=(B+A w²)/(1+w²). Set
k_a=24 sqrt(2)(b-a)sqrt((A-a)(a-B)),
k_b=24 sqrt(2)(b-a)sqrt((A-b)(b-B)).
These are the positive radial exponential rates at the two endpoints in the scaled Hamiltonian time. Partial fractions give
t(w)=k_a^(-1) log((w-w_a)/(w+w_a))-k_b^(-1) log((w_b-w)/(w_b+w)),
up to a real constant. The real logs are chosen on w_a<w<w_b, where t increases from -infinity to +infinity. Equivalently t'(w)=(1+w²)/[12 sqrt(2)(A-a)(A-b)(w²-w_a²)(w_b²-w²)].

## Exact strip and singularity

Continue the two logs into Im w>0 with the first argument in (0,pi), second in (-pi,0). On the real boundary away from the four poles, Im t is 0 on w_a<|w|<w_b, pi/k_a on |w|<w_a, pi/k_b on |w|>w_b. At infinity Im t tends to pi/k_b. At each pole Re t diverges. There is exactly one critical point of t in the upper half-plane, w=i, a simple zero of t'. Its critical value is purely imaginary (with the above real time origin):
T_*=Im t(i)=2 atan(w_a)/k_a+2 atan(1/w_b)/k_b.
On the imaginary axis w=i y, y>0, Im t decreases for 0<y<1 and increases for y>1, because its derivative is t'(iy) (real), with sign -sign(1-y²). Thus T_* is strictly less than both boundary heights pi/k_a, pi/k_b.

For clarity, this critical value is on the boundary of the physical inverse branch, not merely an arbitrary sheet of logarithms. Let S={0<Im t<T_*}. Every component of t^{-1}(S) in the upper half-plane is mapped properly to S: preimages of compact subsets cannot tend to the real boundary, a pole, or infinity by the boundary values just described, and interior boundary points of a component have Im t=0 or T_*. There are no critical points there. The proper unramified holomorphic map is a covering onto S (open and closed image), hence one-to-one on each component since S is simply connected. No component crosses the imaginary w axis, whose Im t is >=T_*. There is exactly one component in Re w>0: lift t=i eta as eta decreases to 0; finite real t forces a boundary limit in the positive real interval (w_a,w_b), where t is strictly increasing and t=0 has a unique preimage and a regular local inverse. Each right-half component therefore agrees with this same local inverse. Near w=i, t''(i) is nonzero purely negative imaginary (the strict quadratic minimum of Im t on the imaginary axis); approaching i horizontally from the right gives Im t<T_* and positive. These points lie in the physical right-half component, so its inverse reaches the critical value. Reflection extends the real inverse through the lower strip. There are no singularities of this inverse on |Im t|<T_*. This argument does not minimize over all logarithmic sheets (which would not identify the physical branch).

On this strip u(w(t)) is holomorphic and nonzero: its poles w=±i and zeros w=±i sqrt(B/A) are on the excluded imaginary axis, while the real branch is regular. The Cartesian coordinates can be reconstructed analytically: (q+ip)^6=u³(cos(6theta)+i sin(6theta))=u_dot/12+i(E+6u-xi*u²+3u³), and the corresponding expression for q-ip has product u^6 with it. Hence neither expression vanishes on the simply connected strip; take the sixth-root lift agreeing with the selected real arc, and reconstruct q-ip=u/(q+ip). This also verifies analyticity of the physical Cartesian trajectory throughout the strip. Near t_*=i T_*, t(w)-t_* has a double zero at w=i, whereas u(w) has a simple pole there. Therefore u(t)~const*(t-t_*)^(-1/2), and q±ip~nonzero const*(t-t_*)^(-1/4), since sin(6theta)->3 and cos(6theta)->±i sqrt(8). Conjugate singularity below the real axis. The strip half-width T_* is maximal for this real heteroclinic of the leading polynomial flow.

## Implication and limitation for splitting

The exact six-hit map in scaled coordinates has step tau=c lambda^4=|d|, c=3 sqrt(3)/128. A first Fourier harmonic of a periodic splitting function with step tau, controlled by the nearest leading complex-time singularity, suggests exp(-2 pi T_*/tau). Numerically T_*=0.1164150005636956271..., 2 pi T_*/c=18.01842807549928458... . Thus candidate logarithmic rate is lambda^4 log(amplitude) -> -18.018428075499... (or |d| log(amplitude) -> -2 pi T_*), IF the first harmonic survives and matching theory transfers this leading singularity to the true map. Neither transfer nor nonzero Stokes coefficient is proved. Use an amplitude/norm of the splitting function, not the logarithm at a possible zero of a signed section gap. Higher harmonics, cancellation, subleading terms in the exponent of order lambda^-2, and different complex singularities of the full map have not been excluded. The result of 201 (beyond all algebraic orders) is unchanged. No proof of exponential upper bound or nonzero splitting, no extrapolation of this formula as a reliable finite-lambda measurement.

For scale illustration ONLY the bare exponential would have negative base-10 logarithms 147.413 (.48), 305.676 (.4), 966.087 (.3), 78253.039 (.1), not predictions with controlled errors at these finite scales. In particular the observed 1e-52 residual of 200 cannot discriminate this scenario from exact connection. A quantitative inner-equation/Stokes analysis is a future research task, not undertaken here. No Planck constant claim.

## Verification and reproducibility

Python 3.13.5, mpmath 1.3.0, 80 decimal working precision. Reproduce in research/scripts/202 with python verify.py. Five radial-factorization and derivative checks at real/complex samples, three independent complex path quadratures of the rational derivative to i, two real radial quadratures; maximum complex path discrepancy 4.17e-82 and real 3.96e-82 (working-precision consistency, not a certified interval bound). Four local tests of (t(w)-t(i))*u(w)^2 approaching nonzero limit i*0.01473139127471974009... . Full 70-significant-digit values retained in results.json. No random data or expensive intermediate state, no new exact-map manifold calculation. The analytic strip proof uses rational reduction and covering argument, not numerical quadrature to rule out closer singularities. This closes the requested finite stage; proceed to overall synthesis when requested.
