# 147. Directional curvature of the direct phase commutator

2026-12-03. NUMERICAL; continuation of 146. No manuscript changes. Actual cached correction /tmp/klin146/step2/correction.npz, base /tmp/klin146/transport.npz, n48,R1.05,m3. This is the rejected full correction of 146 (Krylov80,ridge .1, weight100), accepted at 1/8. Recompute first two direct steps at fixed phase points from the original independent phase training grid, counts43/99/93. Direct g(e) concatenates phase commutators at v0+e*u0 and its two successive normalized returns. g'(0) computed by existing analytic chain rule (145). Norms ||g||=2.5370470216104487e-5, ||g'||=2.5364175019191434e-5, ||g+g'||=4.858678625669735e-7. Central differences along actual correction, not unit direction. Fixed grid; both signs feasible at each tested value.

|e|relative central derivative discrepancy|norm second difference / e²|actual norm g(e)|linear prediction|quadratic prediction (q at .05)|quadratic vector remainder|
|--:|--:|--:|--:|--:|--:|--:|
|.01|.000568418|.0003352874|2.51336195e-5|2.51168755e-5|not evaluated with q(.05)|not evaluated|
|.05|.0000649729|.00033299415|2.45173117e-5|2.41025063e-5|2.45173382e-5|8.23991e-11|
|.125|.0000381936|.00033299675|2.47939863e-5|2.22006128e-5|2.47940164e-5|1.36753e-9|
|.25|.0000792024|.00033298999|2.94123953e-5|1.90309768e-5|2.94130251e-5|5.74692e-9|
|.5|.000295301|.00033299013|5.42744817e-5|1.26930323e-5|5.42786594e-5|2.38193e-8|
|1|.00116860|.00033299136|.000166469303|4.85867863e-7|.000166499542|9.93999e-8|

At e=.001, derivative discrepancy .00477475 and second difference norm .00063862077, suggesting cancellation noise at very small increments; not used as curvature estimate. The second difference norm is very stable from .05 to 1, and at full step the quadratic model predicts the direct training commutator to ~0.018% in norm, vector remainder ~0.06% of actual norm. The linear remainder norm at e=1 is .000166466816. These results support curvature, not a gross first-derivative implementation error, as the dominant explanation along this one correction. Not proof of a uniform derivative bound or all-direction accuracy. No new accepted correction yet.

Reproduce: from /tmp/klin147 OPENBLAS_NUM_THREADS=1 PYTHONPATH=/tmp/klin139:/tmp/klin138 python curvature.py /tmp/klin146/step2/correction.npz .01 .05 .125 .25 .5 1 > curvature2.log. Script scripts/147/curvature.py; checkpoint curvature.npz holds base,dv,g,dg,q2 at .05. Python3.13.5, float64. Earlier exploratory .001 run used q(.001) and is documented separately above. No standard-map coefficient use.


## Second-order correction on the newer accepted iterate

Start from /tmp/klin146/step2/transport.npz (NOT the base of the curvature audit above), n48,R1.05,m3, same exact transport objective, weight100, ridge .1, Krylov60. Let F be the signed stacked residual vector [e,h,d,100*g_ind,100*g_dir], J its analytic derivative in the Krylov basis Q. Compute ordinary regularized Newton correction v=Qa, then q=(F(U+.05v)+F(U-.05v)-2F(U))/.05². Compute second correction b=Q beta with beta minimizing ||J beta+q/2||²+.1²||beta||². Trial path U+t*v+t²*b. This is directional second-order compensation, not full Hessian inversion or exact Newton on the merit function. Fixed train counts43/99/93, holdout69/127/112, all direct points feasible. Base direct residual .00036491690376897336, block .00029673289369222755, independent hold1.3416064145177486e-6, direct hold2.834835024390081e-6, direct train2.4794023349156925e-5. First-order prediction direct .000257143951288849, block .00022236498697113106, independent train1.1260400001388144e-6, direct train1.243983670185875e-6. Weighted stacked directional curvature norm .005510100036166327, relative FD discrepancy .00011071196298703651. First correction norm .0022058199708654153, second correction norm1.8013399331141664e-6, remaining half-curvature norm8.172077602336463e-6 (0.297% of original half-curvature). Cache both before nonlinear trial; initial process timed out after caching.

Matched nonlinear test with same v, same initial coefficients, same points, full step with and without b:

|quantity|ordinary full|second-order full|
|--|--:|--:|
|direct residual|.00025635319853896605|.0002573271637304419|
|block residual|.00022236424855097685|.0002224221079957983|
|direct train L2|2.755360556492074e-5|1.2435841919800025e-6|
|direct hold max|3.179730955427118e-6|1.6886913359881461e-6|
|independent hold max|1.6764335950547604e-6|1.6886913359881461e-6|

Quadratic compensation reduces realized direct training commutator by 22.16 times relative to the matched ordinary trial and agrees with the original linear prediction to 0.033% in norm. Direct hold also improves relative to base, but independent hold worsens relative to base; both trials rejected by the unchanged acceptance rule. Compensated half/quarter trials respectively: direct residual .00030918077308758813/.00033667659559939375, direct train1.2427798324523223e-5/1.8606496089687048e-5, direct hold1.5136167527129984e-6/2.134396397734939e-6, independent hold1.5136167527129984e-6/1.4272317814256752e-6. Both rejected on independent hold. All four completed trials evaluated on fixed feasible sampled grids, no domain failure. No new accepted state in this series; the best accepted iterate is still 146. No claim of accelerated convergence yet. The next test should retain second-order correction while addressing independent-phase maximum defect (e.g. include a separate fixed guard grid or active constraints in the linearized objective; reserve a new independent validation grid). Do not relax holdout silently.

Reproduce in /tmp/klin147/accel: OPENBLAS_NUM_THREADS=1 PYTHONPATH=/tmp/klin139:/tmp/klin138 python ../accelerate.py /tmp/klin146/step2/transport.npz 100 60 .1 > run.log; initial run timed out after saving correction.npz. Then python ../trial.py /tmp/klin146/step2/transport.npz 100 60 .1 correction.npz 1; repeat .5 .25. For matched linear trial, load correction.npz to dict, zero acc array, save linear.npz and run trial.py with linear.npz 1. Same environment. Actual scripts/147/accelerate.py blob26edf7853b3cb74339b4425be3b35b076d031191, trial.py blobd5084863a5c099149ae89d8f1801dbe6df704f92, curvature.py blobbbe5b443f1d3e24ad792bd7b18125d4df9eaa984; all verified against local git hash-object. Logs run.log, trial.log, trialhalf.log, linear.log; no accepted transport.npz. No standard-map coefficients or target scale used, no cross-model or higher-resolution verification in this experiment.
