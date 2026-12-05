# 253. Stable internal inversion and isolation of the boundary amplification

**Normalization correction (2026-12-05, [Research 257](257-magnetic-complex-separatrices.md)).** The /8 Hamiltonian below is twice the actual scaled leading return. For application to the physical return the internal inverse bound and P coefficients must be doubled; the proof and O(D^(-1/2)) rate remain valid. The boundary amplification eta is unchanged.

2026-12-05. PROVEN uniform and O(D^(-1/2)) upper bounds on the inverse of the internal bracket restricted to compatible residuals; PROVEN exponential conditioning of the full operator is isolated in a single scalar boundary projection (up to polynomial factors). VERIFIED exact tail solves reproduce all four physical residual corrections of 252. OPEN uniform control of the actual scalar projection, nonlinear convergence/divergence. Continuation 250–252; no new high-order fit, no manuscript or issue changes.

## 1. Separate the two inverse problems

Use exactly the rational scaled coordinates of 252 (old coordinates = h times scaled coordinates, h=1/sqrt(2)). H6=X²Y²(X²+Y²)/8, a=-1/4, B_D coefficients -2(i-2)(D-2-i) binom(D,i)/(D(D-1)). D denotes even Hamiltonian degree, not wall separation. Norms are max independent monomial coefficient norms. Let I={4,6,...,L}, L=largest even integer <=D/2. Symmetric coefficients H_i count both monomials except on the diagonal. Use lambda_i of 250, w_i=(2-indicator(2i=D))lambda_i, ell(H)=sum_{i in I} w_i H_i. For any H in W_D, first solve eps=ell(H)/ell(B_D), then g=H-eps B_D, ell(g)=0. The remaining equation is {H6,P}=g. It is solvable uniquely by 250. The exponential lower bound for the combined inverse in 251 remains valid (constant scaling changes only constants).

In the independent basis P_i is the coefficient of X^(i-1)Y^(D-3-i)-X^(D-3-i)Y^(i-1), i in I excluding L. The first rows have g_i=d_i P_i+e_(i-2)P_(i-2), P_2=0, where d_i=(D-3i-1)/4, e_i=(2D-3i-5)/4. The final row is g_L=(1+indicator(2L=D)) e_(L-2)P_(L-2). For D=8,10 there is no internal unknown; define its inverse bound zero.

## 2. Backward solve and uniform estimate

The weight recurrence gives lambda_i d_i=-lambda_(i+2)e_i. Hence summing weighted rows from the left through i<L telescopes to lambda_i d_i P_i. By the full compatibility ell(g)=0, the same partial sum equals minus half of the remaining weighted tail. Thus the exact inverse is
P_i = [sum_{j in I, j>i} w_j g_j]/[2 lambda_(i+2)e_i].
No small d_i divides a sequence of recursively amplified earlier terms. In particular
||P|| <= A_D ||g||,
A_D=max_{i in I, i<L} [sum_{j>i}|w_j|]/[2|lambda_(i+2)| e_i].
This is an explicit computable upper bound on the restricted inverse norm, not necessarily its exact induced norm on ell(g)=0.

For i<=L-2, e_i>0 and |lambda_j|<=|lambda_(i+2)| whenever j>=i+2 up to L by the monotonicity in 251. Hence each tail factor <= number of tail indices divided by e_i <= 2(D/2-i)/(2D-3i-5) <= 2/3 for D>=10. Thus A_D<=2/3 uniformly (the unscaled H6 of 250 halves this bound). This bound holds for every compatible g, not just the magnetic examples.

## 3. Decay of the inverse bound

A stronger estimate is possible. For i+2<=D/2 put t=D/2-i>=2. Then
|lambda_(i+2)/lambda_i|=|D/2-3t+1|/(D/2+3t-5).
The denominator is positive and <=2D. Its difference from the absolute numerator is either 6(t-1) or D-4, both >=t-1 for D>=8. Therefore
|lambda_(i+2)/lambda_i| <= 1-(t-1)/(2D).
For any k successive ratios whose final index is <=D/2, the successive t values satisfy t_l>=2(k-l), l=0,...,k-1. The sum of t_l-1 is >=k². Using 1-u<=exp(-u) gives
|lambda_(j+2k)/lambda_j| <= exp[-k²/(2D)].
Since e_i>=D/8 for i<L, the weighted tail formula yields
A_D <= (8/D) sum_{k>=0} exp[-k²/(2D)]
<= (8/D)(1+sqrt(pi D/2)).
In particular A_D=O(D^(-1/2)) and the combined bound is the minimum of this estimate and 2/3. This is a proof for all even degrees, not a fit of large-degree matrix norms.

## 4. Only the boundary subtraction can cause exponential amplification

For a nonzero H define
eta_D = |eps| ||B_D||/||H|| = (|ell(H)|/||H||)(||B_D||/|ell(B_D)|),
g_D_ratio=||g||/||H||.
Then
||P||/||H|| <= A_D g_D_ratio <= A_D(1+eta_D),
|eps|/||H||=eta_D/||B_D||.
Conversely ||g||/||H|| >= max(eta_D-1,0). The internal bracket matrix has row absolute sums bounded by 2D (indeed the scaled coefficients obey a stronger bound), so
||P||/||H|| >= max(eta_D-1,0)/(2D).
The scaled ||B_D||>=1 for even D>=8 by its i=4 coefficient. Thus exponential worst-case amplification of the full inverse must enter via eta_D, not via the internal inversion: polynomial bounds on eta_D imply polynomial bounds on both outputs; exponential growth of eta_D implies exponential growth of ||P||/||H|| up to polynomial factors. A uniform eta_D bound would imply decay O(D^(-1/2)) of internal correction relative to H. This locates the remaining linear conditioning question in one scalar projection, with explicit sufficient criterion |ell(H)|<=C||H|| |ell(B_D)|/||B_D||. No uniform bound for the actual nonlinear H_D is established here. The exact nonlinear residual size and cumulative losses remain separate problems even if eta_D is bounded.

## 5. Actual physical residuals from 252

Read stored exact rational H_i, eps, P_i of 252, recompute g, ell and the backward solve with Fraction. All four P coefficient tables and eps exactly recovered. The results, rounded only for display:

| D | eta_D | ||g||/||H|| | A_D | ||P||/||g|| | A_D||g||/||H|| | full actual amplification |
|---:|---:|---:|---:|---:|---:|---:|
|12|1.235094271|0.235094271|0.285714286|0.285714286|0.067169792|0.067169792|
|14|1.135869251|0.135869251|0.363636364|0.363636364|0.049407000|0.049407000|
|16|1.585412503|1.281987150|0.311111111|0.222222222|0.398840447|0.284886033|
|18|1.716012548|0.716012548|0.307692308|0.307692308|0.220311553|0.220311553|

Thus the actual eta_D stays between 1.13 and 1.72 in these four cases. In D=12,14 the boundary subtraction removes most of the residual norm; D=16 has ||g||>||H||, yet the internal inverse still reduces it enough. The bound captures the observed internal correction exactly at D=12,14,18 and within a factor 1.4 at D=16. No need to assume that ell(H) is strongly canceled term by term (252 found D=12 has no such cancellation). This explains the observed small ratios via the proven stable internal inverse plus the measured modest boundary subtraction, but not the asymptotic reason for the latter.

## 6. Verification

Executed local /tmp/klin253.py using Python standard-library Fraction; exact checks for all 125 even D=8..256 of monotone weights, the rational inequality in section 3, and A_D<=2/3; checked the Gaussian upper bound numerically after computing A_D exactly. A_D at D=16,32,64,128,256: 0.3111111111111111,0.23017902813299232,0.15633255633255633,0.1095337040356555,0.07833373604541052. The products sqrt(D) A_D: 1.2444444444,1.3020892134,1.2506604507,1.2392323983,1.2533397767. All four physical tests use exact stored 252 coefficients, not new fitted jets. Initial naive repeated tail summations to D=1024 timed out; switched to cumulative backward sums and a bounded D=256 verification, which passed. Repository script has portable default input path pointing to results/252-magnetic-actual-residuals.json instead of four local files; this path adaptation has not separately been executed. Run python research/scripts/253-magnetic-stable-internal-inverse.py, optional first argument combined input JSON and second argument output JSON. No expensive numerical state to preserve, no physical orbit tracing. Prior checkpoint 249 untouched.

Next: study the scalar projection ell_D(H_D)/ell_D(B_D) on the actual residuals, in particular whether analytic structure controls eta_D uniformly or polynomially. Do not infer nonlinear convergence from a stable restricted linear inverse or from four finite values. The key unresolved issue is now the boundary code and nonlinear recursion, not internal small divisors.
