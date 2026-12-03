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


## Untouched resolution audit

Phase zero of step2/transport.npz, no reoptimization; unchanged 148/resolution.py. New phase grid N15 span .79 offset .47, counts88/167/152 at both degrees, independently selected.
|quantity|n48|n56|
|--|--:|--:|
|direct residual|4.231986899366774e-5|4.4054178960380175e-5|
|Lambda|40.172018230982964|40.17203406220803|
|phase1 commutator max|2.556841399714571e-7|2.556841399714571e-7|
|phase2 commutator max|2.985961064516651e-8|3.0529294078873725e-8|
|phase3 commutator max|5.555782722765912e-8|1.8818850144874943e-8|

Residues n48 [-.20514171459100497,-.20522979583984874,.20214454499249845], n56 [-.20514171459100497,-.20522980523674034,.20214441044654016]. Both executions exited successfully. Residual rises 4.10% on padding; larger than previous resolution audit but still same order. Lambda relative discrepancy from 140 standard-map value40.17453266180447 is ~.00622%. This is not n56 optimization. Reproduce in step2: same environment, python ../../klin148/resolution.py transport.npz 48 and 56 (audit48.log,audit56.log). 


## First function-level comparison with independent bronze standard-map cycle

Diagnostic only after optimization. Lens phase zero from step2/transport.npz padded to n56, standard-map checkpoint /tmp/klin140/bronze/phase3_64_100.0.npz at n64. Both R1.05. Recompute three direct phases independently, align cyclic order by the unique positive residue, and reflect coordinates when signs of the first stationary join differ (lens sign+1, standard sign-1 at phase zero). No continuous alignment parameters fitted; no standard coefficients supplied to lens optimization. Uniform endpoint grid 19x19 [-.9,.9]^2, compare normalized actions and jets; relative action = max absolute discrepancy / max absolute standard action on same grid. Indices below zero-based; G=A, H=B. Reflected first phase has both first derivatives sign reversed for chain rule.

|lens phase|standard phase|coordinate sign|action|relative action error|absolute mixed derivative error|
|--:|--:|--:|--|--:|--:|
|0|2|-1|G|.00017672515582960134|.00079428|
|0|2|-1|H|.00021983065682228264|.0039011|
|1|0|+1|G|.0000698964460381637|.00178744|
|1|0|+1|H|.00007012172568274452|.00048375|
|2|1|+1|G|.00011623601542163077|.00019781|
|2|1|+1|H|.00015284198872871375|.00027907|

Absolute action errors respectively .00037035,.00354023,.00015677,.00072513,.00016254,.00087981; max first derivative errors .00053685,.00302573,.00032863,.0007134,.00019243,.00077959; max pure second derivative errors .00112528,.00316713,.00183983,.0008077,.00033503,.00042733 (printed precision). Lambda lens40.17203406220803, standard40.17453159641947. Close agreement of all six actions (relative max .022%) provides preliminary function-level evidence, but H contains large linear terms, mixed derivative discrepancies remain significant, and no exact or uniform bound, uniqueness, or continuum convergence established. Compare only once at current accuracy; trend under independent refinement still open. Reproduce from step2 directory: OPENBLAS_NUM_THREADS=1 PYTHONPATH=/tmp/klin139:/tmp/klin138 python ../compare.py transport.npz /tmp/klin140/bronze/phase3_64_100.0.npz > compare.log. Both cycle evaluations completed; executed scripts/150/compare.py blob58cfa97ff4405381a515591e067877da19b607fd verified. Next independently optimize at n56 or n64 (resolution effect now visible), continue guard-constrained quadratic steps and recheck action derivatives. No new spectrum, silver experiment or manuscript edits.
