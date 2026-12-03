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

## Larger Krylov subspace: completed negative trials

Restart from /tmp/klin146/transport.npz, weight100, Krylov80, ridge .1. Base direct residual .0004038104400700238, block .0003294913775804305, independent hold1.4633092677573956e-6, direct hold2.902503808854817e-6, direct train2.5370470216104487e-5. Linear predicted direct .00013599039481907257, block .00012839904198944872, direct train4.858678677809882e-7, correction norm .0016555412952640213. Full trial rejected due to direct commutator deterioration, timeout after printed full trial. Cached correction.npz then reused with trial.py (checks exact coefficient array, orientation and R, does not recompute Krylov solve). Half and quarter trials likewise rejected:
|factor|direct residual|independent hold|direct hold|direct train L2|
|--:|--:|--:|--:|--:|
|1|.00019466797534448417|4.2011459076840563e-7|1.8986590681446813e-5|.00016646930290983126|
|.5|.00025321541001436143|9.403845834254909e-7|6.194719655905345e-6|5.427448167887436e-5|
|.25|.0003264039347622863|1.2140877396760175e-6|3.3610239793535612e-6|2.941239530914369e-5|

All completed trials feasible on fixed sampled domains but not accepted. Timeout before .125 completed, no new accepted checkpoint. Reproduce in step2 directory using python ../direct.py ../transport.npz 100 80 .1, then python ../trial.py ../transport.npz 100 80 .1 correction.npz .5 .25 .125 (same environment as above). Exact trial.py blob86ade3f4cf0f7ad8fdc2b130e96e446ec2e006ee. This result motivates stronger step control rather than relying on the linear prediction alone.


## Accepted cached one-eighth trial

Same cached correction, fixed base and identical resampled grid (recomputed deterministic points from unchanged base), separate command python ../trial.py ../transport.npz 100 80 .1 correction.npz .125. Completed and accepted:
- block .00029673289369222755;
- transported norms [.000283968332,.0000307787514,.000138196501];
- direct residual .00036491690376897336;
- independent train1.3229368611287914e-6, hold1.3417570899898479e-6;
- direct train2.479398629999135e-5, hold2.834835644005551e-6.
Full sampled coverage69/127/112 retained. Actual step2/transport.npz and trial125.log; process exited. Relative to starting 145 checkpoint, direct residual decreased by ~24.3% over the two accepted steps. Both decreases are modest compared to the previous series; the linear predicted direct training residual strongly underestimates the realized residual for full corrections. This may reflect nonlinear propagation and/or derivative error; the new composite commutator tangent was not independently finite-difference tested in 145. Before further tuning, test that tangent along an actual computed correction and quantify the nonlinear remainder. No higher-resolution audit or cross-model comparison performed.
