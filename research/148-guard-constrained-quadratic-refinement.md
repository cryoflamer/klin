# 148. Guard-constrained second-order refinement

2026-12-03. NUMERICAL, continuation of 147. No manuscript changes. Start from actual accepted /tmp/klin146/step2/transport.npz, n48,R1.05,m3. Use same exact transported residual, independent and direct phase training penalty100, Krylov60, ridge .1. No standard-map coefficients or target constants. Convert former holdout grid to guard grid (69/127/112), both independent and direct evaluations. New validation grid N12 span .77 offset .61, counts58/115/96 for both, fixed during trial; does not enter direction calculation. The validation grid participates in acceptance, so a subsequent untouched audit remains necessary.

Let F=[e,h,d,100*g_ind,100*g_dir], Q orthonormal Krylov basis, J=DF Q; guard vector c of both independent and direct commutators, K=Dc Q. Compute a by constrained least squares min ||F+Ja||²+ridge²||a||², subject to |c+Ka| <= .85 times corresponding baseline maximum (componentwise for each of the two guard groups). Use all 1232 signed components (two components per point and two groups), no heuristic removal. Whiten the objective by SVD of augmented matrix [J;ridge I], solve convex quadratic with linear constraints using scipy.optimize.minimize SLSQP, ftol1e-12,maxiter300; require reported success and maximum normalized constraint <=1+1e-6. Direction v=Qa. Estimate q_F and q_c by centered second difference along v at .05. Solve second constrained least squares for b=Q beta, min ||q_F/2+J beta||²+ridge²||beta||² subject to |c+Ka+q_c/2+K beta|<= same caps. Trial U+t*v+t²*b. This is a directional quadratic correction with linear inequalities on predicted endpoint, not a global nonlinear constrained solver. Actual acceptance checks unchanged merit, block, transported and direct residual decreases, both guard maxima nonincrease and both new validation maxima nonincrease.

Both QP solves reported success with maximum normalized constraint .9999999999999679 and .9999999999999994. First-order predictions block .00022134132423510345, direct .00025580537374669706, independent train1.1670153688163736e-6, direct train1.2735301591292007e-6. Weighted residual curvature norm .0058029311325908375, central first derivative relative discrepancy .00011641878230816888. First correction norm .0022523343731956766, second correction norm2.7247782010330395e-6, remaining half-curvature norm8.78398085511631e-6. Initial run reached time limit after caching correction.npz (both directions). Full trial performed separately, accepted:

|quantity|before|after|
|--|--:|--:|
|block L2|.00029673289369222755|.000221368351570614|
|direct L2|.00036491690376897336|.0002559553692561728|
|independent train L2|1.3228513308525905e-6|1.16808017162518e-6|
|direct train L2|2.4794023349156925e-5|1.2775492382913028e-6|
|independent guard max|1.3416064145177486e-6|1.1403972284274033e-6|
|direct guard max|2.834835024390081e-6|1.1403972284274033e-6|
|independent new validation max|1.2548957005753536e-6|1.1053277537698136e-6|
|direct new validation max|2.777613485993591e-6|1.1053277537698136e-6|

Transport norms [.000216134125,.00000963722415,.0000871283021]. All 308 old guard and all 269 new validation points feasible for both independent/direct evaluation. Sampled local feasibility, no uniform/global bound. The direct train norm agrees with first-order prediction within .32%. This is the first accepted full quadratic correction after the negative trials of 147. No proof of convergence, no higher resolution or cross-model comparison yet.

Reproduce from /tmp/klin148: OPENBLAS_NUM_THREADS=1 PYTHONPATH=/tmp/klin139:/tmp/klin138 python guard.py /tmp/klin146/step2/transport.npz 100 60 .1 > run.log; if interrupted after cache, run python trial.py /tmp/klin146/step2/transport.npz 100 60 .1 correction.npz 1 > trial.log with same environment. Exact executed source blobs guard.py a4671588dbffa9b2112358d0d11319051452922e and trial.py dd3555d2bfb2e95058fae3497b92c4653fd207a8 verified by git hash-object and repository readback. Actual accepted transport.npz in /tmp/klin148. Next: continue from accepted state with same guard caps, separate validation, and independently evaluate higher resolution before claiming accuracy.
