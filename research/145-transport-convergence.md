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
