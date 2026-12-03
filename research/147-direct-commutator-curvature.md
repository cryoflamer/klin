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
