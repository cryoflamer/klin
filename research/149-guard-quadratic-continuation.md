# 149. Continuation of guard-constrained quadratic refinement

2026-12-03. NUMERICAL. Continuation of 148. No manuscript edits. Actual /tmp/klin148/transport.npz, n48,R1.05,m3, unchanged guard.py and trial.py from scripts/148 (local git hash-object a4671588dbffa9b2112358d0d11319051452922e and dd3555d2bfb2e95058fae3497b92c4653fd207a8). Weight100,Krylov60,ridge .1, guard caps .85 of each baseline maximum. Same fixed grids within each run, resampled between runs. Train43/99/93, guard69/127/112, validation58/115/96. No standard-map coefficients or target constants used.

Both QPs succeeded, maximum normalized constraints .9999999999999871 and 1.0000000000000004. First-order predictions block .00019531547107512677, direct .0002101857865198861, independent train9.433880186105378e-7, direct train1.0965344351091843e-6. Weighted curvature norm .0014555500092800623, directional central FD relative discrepancy .001659931181115706 (eps .05); first correction norm .001498458602640701, second2.3708067707353093e-6, remaining half-curvature norm8.44032408318957e-6. Initial execution interrupted by tool time limit after cache; separate full trial completed and accepted.

|quantity|before|after|
|--|--:|--:|
|block residual|.000221368351570614|.00019545845146670487|
|direct residual|.0002559553692561728|.00021027216041332375|
|independent train L2|1.1679730837553763e-6|9.462085993295354e-7|
|direct train L2|1.277446712256677e-6|1.0976247014372018e-6|
|independent guard max|1.1408208662189168e-6|9.697139824460521e-7|
|direct guard max|1.1408208662189168e-6|9.697139824460521e-7|
|independent and direct validation max|1.1057195292707434e-6|9.425662450546213e-7|

Transport norms [1.91946264e-4,6.11378135e-6,5.28266691e-5]. All 308 guard and 269 validation points feasible in both evaluations. Full step factor1. Checkpoint /tmp/klin149/transport.npz. Reproduce from /tmp/klin149: OPENBLAS_NUM_THREADS=1 PYTHONPATH=/tmp/klin139:/tmp/klin138 python ../klin148/guard.py ../klin148/transport.npz 100 60 .1 > run.log; after cache if interrupted, python ../klin148/trial.py ../klin148/transport.npz 100 60 .1 correction.npz 1 > trial.log (same environment). No continuum convergence or uniform domain certificate.

## Third full step with larger Krylov subspace

Restart from /tmp/klin149/transport.npz, n48,R1.05,m3, weight100,ridge .1,Krylov80. Same guard and acceptance parameters, deterministic resampling at restart. New reuse.py removes redundant state construction by passing already evaluated zp,zm to residual; no mathematical changes. Both QP solves succeed, max normalized constraints 1.0000000000001434 and 1.000000000000001. Predicted block 8.731393395940796e-5, direct7.357664128135066e-5, independent train9.513877372485818e-7, direct train4.6958752720087406e-7. Weighted curvature .006893623015891295, central FD relative discrepancy .0005605196954537802; correction norm .000497850678353105, second correction5.519366178530287e-6, remaining half-curvature9.850508439195692e-6. Full accepted:

|quantity|before|after|
|--|--:|--:|
|block residual|.00019545845146670487|8.748353193887987e-5|
|direct residual|.00021027216041332375|7.360463185061281e-5|
|independent train L2|9.461408292533449e-7|9.554761897566608e-7|
|direct train L2|1.0975514502281076e-6|4.781225914985116e-7|
|independent and direct guard max|9.702706385006366e-7|8.247306733100146e-7|
|independent and direct validation max|9.430998669790469e-7|7.855375768750505e-7|

Transport norms [6.65127709e-5,7.48775910e-6,2.84820421e-5]; 308 guard and 269 validation points remain feasible. Independent training L2 increased by ~0.99%, permitted by unchanged acceptance rule (aggregate merit and both guard/validation maxima improve; do not claim every diagnostic decreases). Full step factor1. Tool returned timeout but actual bounded process completed, log and checkpoint read back, process no longer running. Actual checkpoint /tmp/klin149/step2/transport.npz. Reproduce in step2: OPENBLAS_NUM_THREADS=1 PYTHONPATH=/tmp/klin139:/tmp/klin138 python ../reuse.py ../transport.npz 100 80 .1 > run.log. Exact script scripts/149/reuse.py blob cbbb46c0ff08d4714f560c6f8d466d3141334ac7 verified. No standard-map coefficients used. No global convergence claim.


## Independent resolution audit after the third full step

Use phase zero from step2/transport.npz, no reoptimization, same resolution.py from 148. Fresh N15 span .79 offset .47 points, independently selected at n48,n56 (equal counts but not necessarily equal phase points), 88/167/152.

|quantity|n48|n56|
|--|--:|--:|
|direct residual|7.360463185061281e-5|7.355631650847976e-5|
|Lambda|40.1712601559663|40.17127591998854|
|phase1 max commutator|6.009902695502944e-7|6.009902695502944e-7|
|phase2 max commutator|4.963882271891151e-8|4.934455666294468e-8|
|phase3 max commutator|5.4896491907818756e-8|2.3397740189778915e-8|

Residues n48 [-.2051439039287678,-.20522036703712543,.2021034029056611], n56 [-.2051439039287678,-.20522037643072297,.20210326889227023]. n56 residual differs by ~.066% from n48. Lambda n56 relative discrepancy from standard map 140 reference 40.17453266180447 ~.00811%. Both executions exited0; logs audit48.log and audit56.log. Reproduce in step2 directory with same environment: python ../../klin148/resolution.py transport.npz 48 and 56. No independent n56 optimization, no new spectrum or function comparison. Direct residual still ~736 times above 1e-7; need continue guard-constrained refinement and subsequent genuinely higher-resolution optimization. No manuscript changes.
