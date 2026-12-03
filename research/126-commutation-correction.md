# 126. Regularized commutation correction of reversible polynomial pairs

2026-12-03. Continuation of 125. PROVEN: endpoint gradient linearization below on regular stationary branches; reversibility and symplecticity preserved by coefficient correction. NUMERICAL: five autonomous m=4 iterations with four commutation corrections. NEGATIVE: reducing commutator alone does not reliably improve action scaling. No manuscript changes.

For composition J=G star H, stationary join y has G_Z(x,y)+H_X(y,z)=0, D=G_ZZ+H_XX>0. Under action variations g,h, dy=-(g_Z+h_X)/D; dJ_X=g_X+G_XZ dy, dJ_Z=h_Z+H_XZ dy. Subtract analogous H star G expression. Solve regularized linear least squares for gradient defect at common outside endpoints; this is NOT exact projection onto commuting pairs. Degree32 input and output polynomials on R=.95 from 125. Corrections in reversal-symmetric Chebyshev basis T_iT_j+(-1)^(i+j)T_jT_i, normalized coefficient norm, i≤j, 0<i+j≤6. Both actions corrected independently, regularization lambda=.001 times diagonal weights (1+i+j)^2; two linearized steps with factors 1,.5,.25,.125 accepting reduced training RMS without losing any training point. Training endpoints 13x13 in [-.8,.8]^2; independent held-out 12x12 in [-.76,.76]^2. Both orders must have a unique detected join with D>0 and negative mixed derivatives; scan33 samples in [-.98R,.98R], Brent xtol1e-14. All five autonomous palindrome iterations finished. Correction applied after first four, no exact standard map after input sampling. Final direct phase-space diagnostic as 125, on separate 5x5 endpoint grid.

|after step|train n|hold n|held-out gradient-defect RMS before|after|max correction coefficient norm|direct P commutator before|after|
|--:|--:|--:|--:|--:|--:|--:|--:|
|1|61|54|5.17854e-7|5.99818e-7|5.48430e-5|2.77506e-6|2.46943e-6|
|2|39|36|5.42014e-6|4.91767e-7|1.16857e-4|1.99163e-5|1.14054e-6|
|3|61|54|5.48026e-6|6.02205e-7|5.66163e-5|2.08024e-5|2.46926e-6|
|4|39|36|5.40896e-6|4.90387e-7|1.19746e-4|2.00946e-5|1.15202e-6|

First correction worsens held-out composition gradient RMS. Other three substantially improve it. The direct diagnostic has 25 successes at odd steps, nine at even steps as 125. Last step direct P error 2.26251182e-5 vs .19844217 without correction (factor ~8771), X error 1.45390127e-5 vs .13202757. The comparison is sampled in respective charts, not a uniform norm or exactly identical physical points.

|q|predicted area ratio|relative error to 125 exact reference|uncorrected relative error|
|--:|--:|--:|--:|
|72|.01848806762629144|-1.28315e-9|-1.28315e-9|
|305|.006358338051721235|-2.82523e-5|-5.76876e-5|
|1292|.018536897152323636|.00102630|.000179468|
|5473|.006338908444018897|-.00328023|-.00154285|
|23184|.018910711839613334|.02102882|-.0434012|

Thus scale errors worsen at steps3,4 and improve at step5. Commutation control is insufficient as sole criterion; correction changes physical action and may introduce relevant perturbations even while reducing defect. No claim of convergence or spectral eigenvalue. Initial input and all references as 125; float64 NumPy2.3.5 SciPy1.17.0 Numba0.65.1. Script project.py preserved in 126; actual run used absolute /tmp/klin125/s32.log and import fallback /tmp/klin125; repository version changes only these paths to CLI and relative import. From scripts/126 run OPENBLAS_NUM_THREADS=1 python project.py 6 .001 /path/to/s32.log. Source hash 3fbc5004233bac2d04479a3d746b7c6d7e03f202 matches path-adjusted local file. Next: restrict corrections to preserve diagonal action profiles and compare independently. No literature novelty claim or Planck constant inference.


## Diagonal and anchor-jet preserving correction

Restrict each correction to (X/R-Z/R)^2 Q(X,Z), where Q has the same reversal symmetry and Q(0,0)=0. Then the entire diagonal action and all derivatives of order ≤2 at the origin are preserved exactly. The basis is obtained from the previous degree≤6 symmetric basis by subtracting its origin value and multiplying by the square; degree≤8, each nonzero coefficient vector normalized, same weights and lambda. This is a linear restriction, not a claim of a unique best approximation. All five iterations completed on the same square, same data and diagnostics. Four corrections preserve sampled diagonal values (65 points per function) within 6.22e-15 and anchor action/gradient/Hessian within 3.56e-15. Float64 roundoff. Max raw reversal error on completed grids 5.99e-13, max join residual 2e-11. Results:
|after step|held-out gradient-defect RMS before|after|direct P error before|after|
|--:|--:|--:|--:|--:|
|1|5.17854e-7|6.34646e-7|2.77506e-6|2.44824e-6|
|2|4.74955e-6|5.47302e-7|1.97477e-5|1.31800e-6|
|3|4.01906e-6|6.43183e-7|1.56943e-5|2.49839e-6|
|4|4.67316e-6|5.39435e-7|1.89902e-5|1.31800e-6|

Final direct commutator X error 1.07263257e-5, P error 1.68304244e-5 on 25 successful points, vs 0.13202757 and .19844217 uncorrected. All diagnostics have same successful-point counts as first variant. Relative scale errors:
|q|predicted area ratio|relative error|
|--:|--:|--:|
|72|.01848806762629144|-1.28315e-9|
|305|.006357535417146486|-.000154482116|
|1292|.018533459527249534|.000840657692|
|5473|.006345619537657747|-.002224988013|
|23184|.018769506362602814|.013404836902|

At final iteration error falls to 1.34%, better than unrestricted correction (2.10%) and uncorrected (4.34%). Earlier steps not uniformly improved. Holding diagonal and anchor jet does not constrain all off-diagonal values used in subsequent compositions. This is a negative result for using commutator alone as RG residual; no evidence of a converged pair or reliable spectrum. The approximation can have a relevant perturbation within the commuting subspace. Possible next experiment: control projection error with derivative-informed interpolation on identical domain and compare higher precision and degree, then examine full-cycle functional residual and parameter sensitivity rather than only commutator. A stronger alternative is representing a common conjugacy or exact commuting pair, but no such representation constructed. No claim of integrability or novelty.

Reproduce from scripts/126: OPENBLAS_NUM_THREADS=1 python diagonal.py 6 .001 /path/to/s32.log. Blob 5d4110f5b287a6f14138ddeba15d86306a1595ca matches executed source. Same library versions and reference scales as above. Both variants used the same exact initial samples from 125. No new critical parameter estimate.
