# 154. Analytic phase-commutator directional curvature

2026-12-04. PROVEN (local derivative identities), VERIFIED (synthetic polynomial test), OPEN (actual degree56 refinement). Continues 153, HEAD 9895c5f. No manuscript edits.

The previous signed samples are documented in 153, but the previous /tmp/klin151, /tmp/klin152 and /tmp/klin153 numerical arrays are absent in this execution environment. No new full weighted scan or optimization on the actual bronze cycle was performed. Do not substitute synthetic coefficients for that cycle.

## Local second jet

For a type-I generating function S_e = S + e D + e^2 E/2 + O(e^3), use p=-S_e,x(x,z), q=S_e,z(x,z). On a C^3 regular branch with nonzero S_xz, write x1,x2,p1,p2 for the input derivatives. Differentiating the two identities gives:

- z1 = -(D_x + S_xx x1 + p1)/S_xz.
- q1 = D_z + S_xz x1 + S_zz z1.
- z2 = -(E_x + 2 D_xx x1 + 2 D_xz z1 + S_xxx x1^2 + 2 S_xxz x1 z1 + S_xzz z1^2 + S_xx x2 + p2)/S_xz.
- q2 = E_z + 2 D_xz x1 + 2 D_zz z1 + S_xxz x1^2 + 2 S_xzz x1 z1 + S_zzz z1^2 + S_xz x2 + S_zz z2.

All derivatives are evaluated at the base root (x,z). Propagate the two jets along A then B and B then A, with zero input jets for a fixed control point; subtract in the order of phase.both. These are derivatives, not Taylor coefficients (second-order Taylor term is e^2 times curvature / 2). Analytic computation needs only base roots, not differences of nearly equal phase defects.

For independent pairs in 151/weighted.py, D is the actual coefficient direction and E=0 along the straight first correction. For transported pairs, E is generally NONZERO: E1 = T''(V0)[v0,v0], E2 = T2''(T1(V0))[D1,D1] + T2'(T1(V0)) E1. Setting these terms to zero is not the actual direct curvature. The full residual also needs curvature of the coefficient transport and the guard vector. This note does not implement the second jet of Step, nor claim the full objective is differentiated analytically.

## Independent test

scripts/154/phase_jet.py implements the local map and commutator identities for Chebyshev coefficients. scripts/154/test_phase_jet.py: two independent reversible degree6 polynomials, radius 1.05, deterministic seed154, five fixed (x,p) points, nonzero first and second coefficient jets, independent 80-decimal mpmath root evaluation using monomial expansions and central differences at h=1e-20. Python3.13.5, numpy2.3.5, mpmath1.3.0. Run OPENBLAS_NUM_THREADS=1 python research/scripts/154/test_phase_jet.py.

First derivative norm .051388533087421126, absolute discrepancy 4.14023294289475e-17, relative 8.056725292880943e-16. Second derivative norm .0196892133534961, absolute discrepancy 2.1290222178571814e-17, relative 1.0813140066254314e-15. Algebraic cancellation check for identical jets and identical path data passes. Exit0. Not a degree56 accuracy or branch certification. The local calculation can still inherit errors from the base roots, coefficient interpolation, and small twist denominators.

## Next

Restore actual coefficients, correction, fixed control points and basis for 152 (persist accepted numerical checkpoints, not only scripts). Compare full curvature at .5 and 1 as in 153, then implement Step second directional jet or centered differences of its analytic first jet (not differences of residual values). Test on matched base and keep acceptance and branch controls unchanged. Existing best accepted result remains 152.
