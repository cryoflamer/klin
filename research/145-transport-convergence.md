# 145. Further exact transport refinement

2026-12-03. NUMERICAL, continuation of 144. No manuscript changes. Actual /tmp/klin144/step4/transport.npz retained. Use same n48,R1.05, m3, exact transported matching defects, penalty100,Krylov40,Tikhonov .1; restore full step to trial list (previous resume.py starts at half). Base train43/99/93, hold69/127/112, direct full same counts. Resampled base train1.6617232046090435e-5, hold8.801586234064018e-6, direct hold.0001468303929615944. Linear prediction block .0006763895658928026, transport [.0005939,.00016593,.00031985], direct .0008377414064260031, train7.022300806020401e-6, correction norm .011158935244185209. Full step accepted:
|quantity|before|after|
|--|--:|--:|
|block residual|.0010462874091092893|.000676844802558989|
|direct residual|.006454068190794759|.0008827638145488255|
|train L2|1.6617232046090435e-5|8.683902846224861e-6|
|independent phase hold max|8.801586234064018e-6|3.3450429596237896e-6|
|direct phase hold max|.0001468303929615944|8.948699084110334e-5|

Transport norms [.00059453,.00043239,.00031896], all 308 direct hold points remain feasible. No global domain or continuum convergence proof. No standard-map coefficients used. Reproduce from /tmp/klin145: OPENBLAS_NUM_THREADS=1 PYTHONPATH=/tmp/klin139:/tmp/klin138 python full.py /tmp/klin144/step4/transport.npz 100 40 .1 > run.log. Actual script scripts/145/full.py blob8e61cf7723d41b525b1a3c27ee950bfb6b97f6bd. Saved transport.npz and correction.npz, process exited.


## Second step of this series

Restart from transport.npz in step2 directory, same parameters and full.py. Resampled base grids same counts, train8.684626439558139e-6, hold3.3557968689423845e-6, direct hold8.951054156425275e-5. Linear prediction block .0003901234527525871, transported [.00035473,.00010696,.00017286], direct .0004902645190128834, train3.4875616450530047e-6, correction norm .006972185639357662. Full trial rejected range/twist. Half accepted: block .0005308308070536556, transport [.00047299,.00028275,.00024559], direct .0006779139842897743, train6.003617576484114e-6, independent hold2.423509866678053e-6, direct hold6.254389609527955e-5. Full sampled direct coverage69/127/112 maintained. Reproduce from step2: OPENBLAS_NUM_THREADS=1 PYTHONPATH=/tmp/klin139:/tmp/klin138 python ../full.py ../transport.npz 100 40 .1 > run.log. Actual checkpoint step2/transport.npz; process exited.


## Third step: include direct phase commutator in linearized objective

Extend full.py to direct.py. For the three direct phases (v0,T0(v0),T1(T0(v0))) use perturbations (u0,DT0 u0,DT1 DT0 u0); apply the existing direct phase commutator tangent at each phase. Add its sampled L2 norm with weight100 to the objective, in addition to the independent-phase penalty. Select feasible direct training subset of independent training points at base, fixed during trials; all 235 training points and 308 holdout points feasible initially. Require direct training L2 decrease in addition to prior acceptance criteria. Chain rule derivative implemented analytically; no separate finite-difference test for this new composite commutator was performed in this experiment. Start step2/transport.npz, weight100, Krylov50,ridge .1. Baseline direct train .0005080235145040681, independent train6.0036375653839696e-6, independent hold2.425818480755737e-6, direct hold6.254925847093418e-5. Linear predictions block .00029428031129360803, transported [.000250036305,.0000190150931,.000182439135], direct .00040584939197751057, independent train2.573764267945457e-6, direct train8.737047161546664e-6, correction norm .008306705012945165. Full and half trials rejected range/twist. Quarter accepted:
- block .0004455860849451296;
- transported [.00039834,.0002251,.00021873];
- direct residual .0005872009485900731;
- independent train4.755846062926942e-6, hold1.575149798704878e-6;
- direct train .0003960531221379971, direct hold4.8709776566790985e-5.
All 308 sampled direct hold points retained. This is a valid additional improvement, not a demonstration of a converged cycle. Reproduce from /tmp/klin145/direct: OPENBLAS_NUM_THREADS=1 PYTHONPATH=/tmp/klin139:/tmp/klin138 python ../direct.py ../step2/transport.npz 100 50 .1 > run.log. Actual source blob4914c06178c981efb8505548ae8e1f7798498eac verified, checkpoint direct/transport.npz; process exited. No use of standard-map coefficients.


## Fourth step: stronger regularization of the direct-phase objective

Restart from direct/transport.npz, unchanged direct.py, Krylov60, penalty100, Tikhonov .3. Resampled base direct train .0003960810016973953, independent train4.755836412038866e-6, hold1.5750301903816322e-6, direct hold4.871324253585829e-5; all 235 training and 308 holdout points feasible for direct composition. Linear predictions block .00038034849227450265, transported [.000358869119,.0000246877541,.000193641151], direct .00048427526703257763, independent train1.6732764084932227e-6, direct train1.980848877094818e-6, correction norm .0007766258145827208. Full step accepted:
|quantity|before|after|
|--|--:|--:|
|block residual|.0004455860849451296|.0003804084754115193|
|direct residual|.0005872009485900731|.0004819632648437383|
|independent train L2|4.755836412038866e-6|2.3889797155912452e-6|
|independent hold max|1.5750301903816322e-6|1.5649860343192046e-6|
|direct train L2|.0003960810016973953|.00002919821577583936|
|direct hold max|4.871324253585829e-5|3.3246641620854334e-6|

Transport norms [.000358867421,.0000385222326,.000193544169]. All 308 sampled direct holdout points retained. Stronger ridge and inclusion of direct commutation in objective together yield a particularly large reduction of direct commutator; separate causal effects not isolated. Direct residual remains above the target 1e-7. Reproduce from /tmp/klin145/direct2: OPENBLAS_NUM_THREADS=1 PYTHONPATH=/tmp/klin139:/tmp/klin138 python ../direct.py ../direct/transport.npz 100 60 .3 > run.log. Checkpoint direct2/transport.npz, correction.npz, process exited. No independent higher-resolution verification or cross-model comparison yet. No manuscript edits.
