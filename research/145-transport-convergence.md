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
