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