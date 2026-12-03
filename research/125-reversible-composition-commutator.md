# 125. Reversible palindromic composition and commutator diagnostics

2026-12-03. Continuation of 124. PROVEN: common reversibility of palindromic composition for even m; coefficient projection preserving reversal. NUMERICAL: independent initial derivative validation and direct phase-space commutator, three full-square autonomous iterations for m=4. NEGATIVE: commutator and scale errors grow despite restored reversibility; ordinary ordering fails second full-square iteration. OPEN: control commutation and interpolation error, reliable fixed pair/eigenvalues. No manuscript changes.

## Structure
In the symmetric endpoint gauge the exact return action satisfies G(x,z)=G(-z,-x) on compatible reflection branches (reverse and negate the lifted path, translating by its winding). This implies reversibility of the generated map with I(x,p)=(-x,p): I A I=A^{-1}. For even m=2k replace B∘A^m by A^k∘B∘A^k. For commuting exact maps these are identical; for approximate reversible maps the latter is reversible without commutation, since conjugation by I inverts each factor in the palindrome. For endpoint actions this is G^star k star H star G^star k. At the chosen symmetric stationary origin branch the diagonal force vanishes. Impose action reversal exactly in coefficients by c_ij=(c_ij+(-1)^(i+j)c_ji)/2, and use the same gauge for both actions. Axis balancing with f odd preserves this reversal. No commutation projection has been implemented. For any invertible maps on compatible domains, with group commutator [A,B]=A B A^{-1} B^{-1}, [B A^m,A]=[B,A]; [A^k B A^k,A]=A^k[B,A]A^{-k}. After normalization this is conjugated by the chart change. Hence these algebraic compositions do not eliminate a nontrivial group commutator; the chart may amplify its coordinate defect. This identity does not specify measured growth on different sampled domains or after interpolation.

## Experiment
Same m=4,K=.804725446277794, q17,q4 degree32 Lobatto pair on [-1.25,1.25]^2 from 124. Reuse exact input action samples. Independent binary128 evaluation at degree13 Lobatto nodes on same square (196 pairs, 392 segment solves, four corners overlap initial grid; all others distinct). In both modes initial action/gradient/mixed derivative maximum errors approximately 1.036e-9,3.459e-8,9.903e-8; max pure second derivative 1.873e-5. Input action data exactly satisfy reversed transpose symmetry in float64. Compare original order without symmetry projection and palindromic order with projection, same degree and square; both use identical nearest-neighbor continuation from center on output grid, with damped join Newton (40 iterations,24 halvings, tolerance2e-11), negative sampled twists, positive join Hessian at solved points, no extrapolation. Fixed point solved on diagonal as in 124. All output stages use only the polynomial input pair, no exact standard map evaluator. Numba accelerates polynomial evaluation; output derivatives from analytic coefficients. First palindrome seed sign*(1,2,-2,-1)/4, ordinary sign*(1,2,3,4)/4, alternating sign by iteration.

Commutator diagnostic: choose 25 outside endpoint pairs x,z in [-.2,.2] on 5x5 uniform grid, find positive-Hessian stationary join of A then B by sign scans (97 points) and Brent xtol1e-13, verify negative mixed derivatives at join. From initial p=-G_x and known AB output (z,H_z), independently apply B then A by inversion of each type-I generator using Brent, checking negative twist on 65 sampled values on entire allowed interval. All 25 succeeded in every recorded diagnostic; no multiple detected positive-Hessian joins, no domain failures in these controls. Not exhaustive uniqueness or uniform commutation estimate. Maximum absolute coordinate differences (not group commutator evaluated at identical points across generations):
|mode|step|X error|P error|
|--|--:|--:|--:|
|ordinary|0|5.77163e-8|1.89102e-7|
|ordinary|1|2.2786e-4|3.3051e-4|
|palindrome|0|5.77161e-8|1.89101e-7|
|palindrome|1|2.2764e-4|3.3073e-4|
|palindrome|2|1.16903e-3|1.26049e-3|
|palindrome|3|4.17248e-3|5.97373e-3|

Ordinary first step reproduces 124 with area .01848808229941687, outer extent1.16838974408, center shift9.62174e-8; second origin solved with area .00634962150811168 and shift-.00085845935, but full grid failed join damping at X≈0,Z=-1.039337. This time nearest-neighbor continuation was used in both modes. Palindrome completed all 3 output squares, 6534 new action values (3*2*1089). Before projection max reversal error of output actions ≤6.49e-13 and origin force ≤1.44e-14, center shift zero on all three steps. Join residual ≤2e-11. Extents .84536770526,.65777162283,.84613568283, much smaller than ordinary first step. Area scales compared to independent 119 m4.log kind0 A ratios (computed with Decimal):
|q|palindromic predicted area|reference|relative error|
|--:|--:|--:|--:|
|72|.01848804965929447|.01848806765001449|-9.73098993e-7|
|305|.006368483299308766|.006358517694415443|.00156728429|
|1292|.01981150203751576|.01851789231863817|.0698572870|
Thus better domain/structure, but not reliable third scale (about 7% error). Neither monotonic correlation with commutator nor structural projection proves causality; comparing generation charts changes the norm and phase points. No fixed pair, spectral eigenvalue or new criticality estimate. The common rectangle is only sampled, not certified invariant.

## Reproduction
Actual /tmp/klin125, NumPy2.3.5 SciPy1.17.0 Numba0.65.1 float64; initial exact samples binary128 from 124. Reproduce degree32 input via scripts/124/sample 4 17 32 1.25 > s4_32.log; independent test ./sample 4 17 13 1.25 > hold.log. Run OPENBLAS_NUM_THREADS=1 python check.py 32 0 0 s4_32.log hold.log and similarly 32 1 1. Source blob 251c90c20f632a6e35e606d3407ca784adeb3022 equals executed file hash. Reference areas available from 119 scale.cpp run 4 1292, take kind0 A ratios. No literature priority audit, no relation to fundamental Planck constant. Next: narrower common palindrome domain, degree dependence and/or derivative-constrained interpolation; measure both commutator and independent scale errors before attempting spectrum.


## Narrower common palindrome domain: five autonomous steps

After saving the broad-domain result, resample only the initial q17,q4 pair with n32,R=.95. Independent n13 check on same square. Same palindrome and reversal projection, same nearest-neighbor continuation; run five full output grids, all on the identical square, no exact evaluator after initial sampling. 10890 new action values. The initial maximum off-grid action, gradient, mixed and pure second derivative errors are 3.027e-12,1.678e-10,1.413e-9,1.194e-7. Same order as the broad experiment but smaller domain. All five grids completed, max intermediate extent .790678, max join residual 1.991e-11, max raw output reversal discrepancy 6.267e-13, max origin force 7.14e-15; zero horizontal recentering throughout. Reference area ratios of kind0 from 119 m4final.log, Decimal calculation.

|q|predicted area ratio|reference|relative error|
|--:|--:|--:|--:|
|72|.01848806762629144|.018488067650014489|-1.28315e-9|
|305|.006358150886889508|.006358517694415443|-5.76876e-5|
|1292|.018521215688190144|.018517892318638167|1.79468e-4|
|5473|.006349957780233542|.006359769949559830|-1.54285e-3|
|23184|.017717387830992175|.018521232264864886|-4.34012e-2|

The third-step scale error improved from 6.986% to .01795%, but fifth error is 4.34%, no reliable asymptotic convergence. The two orders of composition have different common domains: for the narrower square the commutator diagnostic succeeds only for 9 out of 15 detected stationary endpoint joins at even-numbered steps 0,2,4 (six fail range/twist checks); odd steps 1,3,5 have all 25 successes. Ten of the 25 endpoint pairs at even steps have no detected positive-Hessian join in the interval. Thus maxima below are conditional on successful points, NOT comparable uniform norm estimates, and the square is not a globally invariant domain.

|step|successful commutator points|max X error|max P error|
|--:|--:|--:|--:|
|0|9|2.33299e-10|4.31298e-10|
|1|25|1.49453e-6|2.77506e-6|
|2|9|1.62981e-5|2.14475e-5|
|3|25|2.7380e-4|4.4491e-4|
|4|9|4.63718e-3|6.47736e-3|
|5|25|.13202757|.19844217|

The last-step commutation error is large in the normalized chart, despite exact reversal symmetry. Narrowing substantially helps but does not solve the commutation problem. No causal isolation of interpolation, commutation and precision errors, no spectrum. Reproduction: from scripts/124 run ./sample 4 17 32 .95 > s32.log and ./sample 4 17 13 .95 > h95.log; from scripts/125 run OPENBLAS_NUM_THREADS=1 python narrow.py 32 .95 s32.log h95.log (paths relative to actual log locations). narrow.py blob b4acf296d5edc20e38cd8b266640713a5b772df5 matches executed file. Use 119 seed4_23184_[01].txt generated as in 119 to reproduce its high-period reference. Next investigate interpolation of derivatives, higher precision, and explicit common-map constraints; do not extract critical exponents from the fifth step.
