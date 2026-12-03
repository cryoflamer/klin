# 152. Continuation of bronze lens degree56 refinement

2026-12-03/04. NUMERICAL. Continuation of 151. Actual /tmp/klin151/weighted/transport.npz, n56,R1.05,m3. Unchanged 151/weighted.py and trial_weighted.py, weight100 independent,300 direct,Krylov80,ridge .03, caps .85. Train43/99/93, guard69/127/112, validation58/115/96; resampled at restart, fixed within trials. No standard-map coefficients or target constants used. Local weighted.py hash53b29606172f448a27dc2ee0695a47c8c3dc75c3 checked. Three runs timed out after basis, positive curvature, and correction cache respectively. Both QPs succeeded, normalized caps 1.0000000000000189 and .9790847159994707. Predicted block2.491513878217279e-5,direct2.3861387470760478e-5,independent train2.142001079333942e-7,direct train1.6580144166431505e-7. Curvature norm7.47889170745701e-5, relative central FD discrepancy .02449006123381024, first correction norm .0003643515392115765, second3.043169725783377e-6, remaining half-curvature2.1497970096922763e-5. Directional derivative audit is becoming noisy; no certification of its accuracy. Separate nonlinear trial exited successfully and accepted full step.

|quantity|base|accepted|
|--:|--:|--:|
|block|2.9780805540226302e-5|2.503797473574241e-5|
|direct|2.7682492257436904e-5|2.4112383947931532e-5|
|independent train L2|2.2569193872506173e-7|2.1243990991401242e-7|
|direct train L2|1.7063453087595577e-7|1.6915881619521416e-7|
|both guard maxima|1.4458730213107174e-7|1.2031996476924434e-7|
|both validation maxima|1.3433677004126565e-7|1.1226475737924346e-7|

Transport norms [2.37909680e-5,2.63855731e-6,2.71509570e-6]. All fixed guard and validation points feasible; full direct coverage69/127/112 retained. Actual /tmp/klin152/transport.npz. Reproduce from /tmp/klin152: OPENBLAS_NUM_THREADS=1 PYTHONPATH=/tmp/klin139:/tmp/klin138 python ../klin151/weighted.py ../klin151/weighted/transport.npz 100 80 .03 > run.log (repeat identical command for resume.log and resume2.log); then python ../klin151/trial_weighted.py ../klin151/weighted/transport.npz 100 80 .03 correction.npz 1 > trial.log, same environment. No continuum proof, manuscript edits or standard-map fit. Next repeat independent resolution and comparison.
