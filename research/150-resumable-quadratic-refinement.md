# 150. Resumable guard-constrained quadratic refinement

2026-12-03. NUMERICAL. Continuation of 149. No manuscript changes. Actual /tmp/klin149/step2/transport.npz, n48,R1.05,m3, weight100,Krylov80,ridge .1, unchanged guard caps .85 and acceptance rules. Train43/99/93, guard69/127/112, validation58/115/96. First run with 149/reuse.py interrupted after first QP, no accepted result. Added cache.py preserving projected basis and matrices and each signed curvature evaluation separately; checks exact base coefficient array and scalar parameters, and exact direction for curvature cache. Caches are for identical code/environment and fresh directory per base; not validated for use across code changes. Restart completed, reproduced identical first-order diagnostics. Both QPs succeeded, max normalized constraints .6911836236301862,.6926743449275726 (inactive caps). Predicted block5.354753688451352e-5,direct5.488466828518249e-5, independent train3.9830501131395004e-7,direct train3.3024897750000575e-7. Curvature norm .0005631431517300801, relative FD discrepancy .0024659862300646074, first correction norm .00029194117432825207, second2.237067962691063e-6, remaining half-curvature7.754835856562281e-6.

Fourth full quadratic step accepted:
|quantity|before|after|
|--|--:|--:|
|block residual|8.748353193887987e-5|5.360202190099718e-5|
|direct residual|7.360463185061281e-5|5.4902510343757966e-5|
|independent train L2|9.552298009429485e-7|4.014231675757516e-7|
|direct train L2|4.780196839095476e-7|3.318095877412455e-7|
|independent and direct guard max|8.240799644898544e-7|4.851963734120446e-7|
|independent and direct validation max|7.849256929981507e-7|4.6986755075639763e-7|

Transport norms [4.85131598e-5,2.22700457e-6,2.10668167e-5]. Full sampled coverage preserved. No standard map coefficients used. Actual /tmp/klin150/transport.npz, correction.npz, basis.npz, curv1.npz, curv-1.npz. Reproduce in /tmp/klin150: OPENBLAS_NUM_THREADS=1 PYTHONPATH=/tmp/klin139:/tmp/klin138 python cache.py ../klin149/step2/transport.npz 100 80 .1 > cache.log; if interrupted repeat exact same command (resume.log). Python3.13.5. Actual script research/scripts/150/cache.py blob09552b59f2b79db178bddfc85efd236f668d1ae7 verified. No global convergence proof.


## Fifth full step with reduced regularization

Start /tmp/klin150/transport.npz, same n48, R1.05, m3, weight100, Krylov80, ridge .03 (down from .1), identical guard caps, acceptance and resampling procedure. New step2 directory, first run again timed out after caching basis and positive curvature sample; restart completed. Both QPs succeeded, normalized constraints .9166838078370453,.9133854586878277. Predicted block4.453414490514534e-5,direct4.227997990555195e-5, independent train3.608123762282372e-7,direct train2.852061701666656e-7. Curvature norm .0003370951245172155, relative FD discrepancy .006483713963198295, first correction norm .0009024200412652286, second7.508331797021646e-6, remaining half-curvature7.8648530826237e-6. Full step accepted.

|quantity|before|after|
|--|--:|--:|
|block residual|5.360202190099718e-5|4.4642909865169675e-5|
|direct residual|5.4902510343757966e-5|4.231986899366774e-5|
|independent train L2|4.014020002064299e-7|3.6132715459400946e-7|
|direct train L2|3.317721615757892e-7|2.853800697173948e-7|
|independent and direct guard max|4.85311450248993e-7|3.767739907845069e-7|
|independent and direct validation max|4.699783915373956e-7|3.6201433317728515e-7|

Transport norms [4.11495818e-5,1.84253067e-6,1.04599545e-5]. Full coverage of 308 guard and 269 validation points retained. No standard-map coefficients used. Actual step2/transport.npz, correction.npz and caches. Reproduce from /tmp/klin150/step2: OPENBLAS_NUM_THREADS=1 PYTHONPATH=/tmp/klin139:/tmp/klin138 python ../cache.py ../transport.npz 100 80 .03 > run.log; repeat exact command to resume (resume.log). Both residuals decrease, but fifth step is not substantially faster than fourth; cannot attribute convergence rate to ridge alone. No convergence proof.
