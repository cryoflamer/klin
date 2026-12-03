# 156. Chebyshev Step second directional jet

2026-12-04. VERIFIED on synthetic degree8 discretization. Continues 155. No manuscript edits or changes to legacy Step. scripts/156/step_jet.py implements the complete second derivative including moving endpoints, anchor scale, Schur curvature, single-action branch, common linear gauge and coefficient transform. Input V+e*d+e²*a/2; output T' and total T''. The second jet may be chained by passing the previous first and second jets as input. Uses cached Step coordinates and vectorized Chebyshev derivatives, no new nonlinear root solves. Currently uses separate NumPy linear solves rather than explicitly caching factorizations; performance not yet measured at degree56.

Test on the same reversible quartic actions as 155, padded to degree8, R1.05,m3,sign+1, seed156, independent random degree4 symmetric directions scaled .002 and .0005. Anchor [0,.12390027,-.16384441,-.06823735,0], area .001172152299132177. Relative first derivative vs Step.matvec 3.4311928935212703e-12; relative linear incoming acceleration check ||jet2(d,a)-jet2(d,0)-matvec(a)||/||matvec(a)||=6.450593286370218e-12.

|h|first central FD relative error|second central FD relative error|
|--:|--:|--:|
|.02|1.7595232045718056e-6|1.5953485145150528e-6|
|.01|4.3988072419910544e-7|4.0662758324285245e-7|
|.005|1.0996909706736156e-7|1.8764220085897253e-7|
|.0025|2.750581305220886e-8|5.403813157510109e-7|
|.00125|6.863228209317286e-9|2.767874828813022e-6|

Second derivative checked independently by central difference of existing matvec along the curved input path (including changing input tangent), h=.0025, relative discrepancy 4.995176200832974e-8. All assertions passed, exit0. Notice the second derivative from residual differences deteriorates at small increments even in this example. No claim of degree56 accuracy, physical bronze orbit, convergence or speedup.

Reproduce from repository root: OPENBLAS_NUM_THREADS=1 PYTHONPATH=research/scripts/138 python research/scripts/156/test_step_jet.py. Executed in Python3.13, NumPy2.3.5 SciPy1.17.0; local copies contained the relevant unchanged definitions of Poly, Chain, Step, sym, unpack and vec from 138 (unrelated functions omitted); new scripts saved verbatim. Lightweight deterministic test, no expensive or accepted numerical state to preserve. Actual Research 152 arrays still absent. Next integrate with 154 and weighted residual/guard assembly, then recover actual state or independently reconstruct bronze seed with checkpoints.
