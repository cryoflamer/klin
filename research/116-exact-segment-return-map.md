# 116. Exact discrete section reduction and metallic return words

2026-12-03. Continuation of 115. PROVEN: exact stationary segment composition on regular branches, Schur complement and determinant identity, mechanical return word for an ordered rational hull (and analogous induced rigid rotation on an irrational conjugate circle), exact quadratic saddle action. NUMERICAL: 56 section reductions and perturbed-endpoint reconstructions, 56 word comparisons, 90 linear action checks. OPEN: global return domains and branch transitions, efficient analytic nonlinear segment approximation, dynamical renormalization and physical lens/wedge transfer. No manuscript changes.

## 1. Exact local map

Standard map lift F(x,y)=(x+y+K sin(2πx)/(2π), y+K sin(2πx)/(2π)); action L(a,b)=(b-a)^2/2+U(a), U=K(1-cos(2πa))/(4π²). For fixed integer N, G_N(a,b)=stat sum_{j=0}^{N-1} L(x_j,x_(j+1)), x_0=a,x_N=b. Internal equations x_(j+1)-2x_j+x_(j-1)=U'(x_j). On a smooth stationary branch with invertible internal Hessian H (N-1 by N-1), endpoint derivatives G_a=a-x_1+U'(a), G_b=b-x_(N-1), hence y=-G_a, y'=G_b. If G_ab≠0 this gives local canonical map equal to F^N on that branch. With cut endpoints fixed, internal variables of separate segments are independent; total reduced action sum_i G_(N_i)(a_i,a_(i+1)) is exact on chosen branches. Variation over cut endpoints matches incoming and outgoing momenta, hence reconstructs full stationary orbit. Unlike continuous center constraints of 113–115, there are no non-neighbor couplings for fixed cut indices.

For N≥2, H diagonal 2+U''(x_j), adjacent diagonals -1. Schur complement A=G_aa=1+U''(a)-(H^-1)_11, B=G_bb=1-(H^-1)_(N-1,N-1), C=G_ab=-(H^-1)_(1,N-1)=-1/det H (cofactor formula for this tridiagonal matrix). For N=1 take A=1+U''(a), B=1,C=-1, det empty H=1. Local Jacobian J=[[-A/C,-1/C],[C-BA/C,-B/C]], determinant1. Positive definite H implies twist C<0. Product of J over segments equals derivative of original full iterate, so residue R=(2-trace)/4 and all eigenvalues coincide exactly in exact arithmetic. This is not a new calculation of critical K, nor a proof of a universal critical exponent.

## 2. Event map and domain

For a threshold s in (0,1), an event is a forward crossing of x=k+s detected between consecutive iterates. At the crossing state, quotient by integer translation x→x-k. A return domain can be specified by s≤x<s+1, x-y<s, y>0, with previous step crossing only one threshold (x-y≥s-1) and future first crossing of s+1, without skipping or reversing. On a subdomain of constant first-return N the map is F^N followed by x→x-1. Each such branch is exactly symplectic. No global smoothness, twist, coverage, or completeness asserted across return-time discontinuities, backwards orbits or skips. A fixed-N stationary endpoint branch must still satisfy first-crossing inequalities; stationarity alone does not select it.

## 3. Actual numerical run

At seven stored K values (108), original two reflection branches for p/q=m/(m²+1), (m²+1)/(m³+2m). Original float64 damped half-orbit Newton continuation from K=0, 201 steps, residual 2e-14; full lifted X. Thresholds .47,.53. Partition using floor(X-s) differences and require positive increments and no skipped threshold. 7*2*2*2=56 tests, 1708 segments, 13860 full orbit nodes counting both threshold tests. For each segment solve independently using ONLY endpoints and N, with hyperbolic seed x_j=s0+[(a-s0)sinh(h(N-j))+(b-s0)sinh(hj)]/sinh(hN), s0=floor(a)+1 in normalized cell, h=acosh(1+K/2). Tridiagonal damped Newton, max60 steps, max25 halvings, residual <2e-14. Schur complement via two tridiagonal solves, positive smallest internal eigenvalue verified. All segments recovered original branch. Then perturb retained endpoints by 5e-5 sin(2π(i+.37)/p), solve reduced cyclic Hessian system, max25 Newton steps, max20 halvings, residual <5e-14, recompute every segment from endpoints, no internal original seed. All 56 returned same event word. This local reconstruction uses original itinerary and near-orbit endpoints; not autonomous orbit discovery.

|metric|max abs difference or range|
|--|--:|
|reconstruction at original endpoints|4.26325641456e-14|
|total action vs direct|9.19490178442e-15|
|retained gradient at original endpoints|3.08642000846e-14|
|segment Jacobian vs direct product|2.83717493943e-13|
|segment determinant error|5.48450174165e-13|
|orbit residue discrepancy|3.97083708970e-8|
|min internal Hessian eig|.260703690507|
|min -G_ab|.005108762748|
|perturbed endpoint reconstructed orbit discrepancy|2.53538715356e-7|
|perturbed endpoint residue discrepancy|1.04580913440e-6|
|perturbed endpoint gradient max|4.95714580495e-14|
|perturbed Newton iterations|2–5|

All arithmetic float64 except Jacobian multiplication and action accumulation numpy.longdouble; large-period conditioning matters. Residues compared at same K, not independent critical crossings. Exploratory linear interpolation seed with perturbation 5e-4: 40/56 completed, 16 failures (mostly segment damping). Alternative K continuation with linear seed timed out after 38 successes and one reduced-Newton failure; not used as accepted final result. Hyperbolic seed and smaller perturbation succeeded in all 56. No interval arithmetic or global basin claim.

## 4. Exact metallic return word

Let a strictly ordered lifted rational hull H satisfy H(u+1)=H(u)+1, x_n=H(theta+n p/q), 0<p/q<1. For rational case a strictly increasing piecewise linear interpolation of sorted hull points suffices. Let H(c)=s. Forward event time n_k is first integer with theta+n_k p/q≥c+k, so n_k=ceil((c+k-theta)q/p). Thus N_k=n_(k+1)-n_k is a mechanical word of slope q/p, taking floor(q/p) or ceil(q/p), with phase intercept. For coprime rational p,q all possible intercepts yield cyclic shifts of canonical word floor((k+1)q/p)-floor(kq/p). At each of the 56 tested orbit/threshold cases, strict sorted hull gap positive (minimum 3.18540555142e-5), and measured ordered word exactly a cyclic shift of that canonical word. For p=m,q=m²+1: m-1 segments length m and one length m+1. For p=m²+1,q=m³+2m: m²+1-m segments length m and m length m+1.

For irrational ordered circle conjugate to rotation rho, use overshoot r_k=(theta+n_k rho-c-k)/rho∈[0,1), M=1/rho, N_k=ceil(M-r_k), r_(k+1)=r_k+N_k-M. For metallic M=m+1/M, rho=1/M, this is r'=(r-rho) mod1; lengths m,m+1 with asymptotic long-segment fraction rho. This is exact arithmetic self-similarity of event order conditional on ordered conjugate dynamics, not dynamical renormalization, not a derivation of scaling eigenvalues. It motivates studying the two segment maps G_m and G_(m+1), and their compositions under continued fraction.

## 5. Exact saddle quadratic model

For linearized action L_lin(u,v)=(v-u)^2/2+K u²/2 about integer saddle, h=acosh(1+K/2), endpoint solution u_j=[a sinh((N-j)h)+b sinh(jh)]/sinh(Nh). Substitute or integrate endpoint derivatives:
G_N^lin(a,b)=K(a²-b²)/4 + (sinh h)/2 [(a²+b²)coth(Nh)-2ab csch(Nh)].
Mixed derivative -sinh h/sinh(Nh) ~ -2 sinh h exp(-Nh). Diagonal interaction corrections O(exp(-2Nh)). This is exact for quadratic model, not for full nonlinear core; endpoints near x=half-integer are not small saddle deviations. The coupling exponential arises from exact propagation through saddle neighborhood, and provides an analytic basis for a core–tail–core composition, without arbitrary continuous interpolation of N. Numeric check 90 linear cases (K=.025,.2,.45,.8,1.5; N=1,2,4,8,16,32; endpoints (-.13,.09),(.04,.17),(-.08,-.11)), max absolute action difference 6.93889390391e-18.

## Reproduction and next step

Actual runs /tmp/klin116, Python3.13.5, NumPy2.3.5, SciPy1.17.0, deterministic. OPENBLAS_NUM_THREADS=1 python tail.py > tail.log; OPENBLAS_NUM_THREADS=1 python words.py > words.log. Source tail.py blob e5a25a9cf809ed8b3b886128e2f38b3aa1ce10b7 matches executed file via git hash-object; words.py hash 2c90770c367fe87f37dbbd21f4dcb6f5083be91d. Linear check inline formula above, no new critical parameter, no external literature priority audit. Next: derive and validate nonlinear core–linear saddle–nonlinear core segment composition, compare G_m/G_(m+1) and their derivatives to exact segment maps across return domains, seek explicit or controlled asymptotics of dynamical renormalization; test transfer to original billiards. No connection to fundamental Planck constant established.
