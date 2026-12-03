# 146. Adaptive regularization of the transported cycle

2026-12-03. NUMERICAL. Continuation of 145, no manuscript changes. Actual /tmp/klin145/direct2/transport.npz retained. Same n48,R1.05,m3, direct.py (verified local git hash-object 4914c06178c981efb8505548ae8e1f7798498eac), penalty100,Krylov60; reduce Tikhonov coefficient from .3 to .1. No standard-map coefficients or target constants used.

Base training counts43/99/93, independent and direct holdout69/127/112. Fixed within trial, resampled at restart. Base block .0003804084754115193, direct .0004819632648437383, independent train L2 2.3889408190192455e-6, hold1.5650336799843956e-6, direct train2.919900024165573e-5, direct hold3.3245991283292753e-6. Linear predictions block .00028609756161540964, transported norms [.000277583305,.0000139289026,.000108561268], direct .00033306230655797325, independent train1.0590752292827178e-6, direct train1.4269765664769157e-6, correction norm .0031815296248040156. Full trial reduced direct residual to .00033256092954315287 but worsened both holdout maxima and direct train, rejected (not a range/twist failure). Half accepted:
|quantity|before|after|
|--|--:|--:|
|block residual|.0003804084754115193|.0003294913775804305|
|direct residual|.0004819632648437383|.0004038104400700238|
|independent hold max|1.5650336799843956e-6|1.4631726714675608e-6|
|direct hold max|3.3245991283292753e-6|2.9025249039804635e-6|
|direct train L2|2.919900024165573e-5|2.5369312196924543e-5|

Transport norms [.000315677820,.0000318164594,.000150966586], independent train1.4827284871003458e-6. All 308 sampled direct hold points retained. Reproduce in /tmp/klin146: OPENBLAS_NUM_THREADS=1 PYTHONPATH=/tmp/klin139:/tmp/klin138 python /tmp/klin145/direct.py /tmp/klin145/direct2/transport.npz 100 60 .1 > run.log. Actual saved transport.npz and correction.npz, process exited. Python3.13.5. No continuum or uniform domain proof.