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


## Degree64 audit and third function-level comparison

Run unchanged 148/resolution.py on actual accepted transport.npz, n64, no reoptimization. Direct residual2.4148566159751943e-5 (+.1501% vs n56), Lambda40.17311328609281, residues [-.205181708325995,-.2052365793699213,.20218108350109848]. Independent phase grid N15 span .79 offset .47, counts88/167/152, maxima8.63180514287798e-8,2.983794078481594e-8,1.2304971375165508e-8. The three maxima are modestly WORSE than 151 on this audit (grids selected anew), despite improvement of fixed optimization controls. No monotone independent audit claim.

Repeat 150/compare.py, lens n56, standard n64, R1.05, same phase alignment, signs, and uniform endpoint grid19x19 [-.9,.9]^2. Both scripts exited0. Lambda lens40.173112818891, standard40.17453159641947; lens residues [-.205181708325995,-.20523657843194196,.20218109558584643], standard [-.20524535067320107,.20223001947892538,-.20524668859693365].

|lens phase|standard phase|sign|action|relative action discrepancy|absolute mixed derivative discrepancy|
|--:|--:|--:|--|--:|--:|
|0|2|-1|G|.00010239025748994416|.00044342|
|0|2|-1|H|.00012555015545049147|.00223822|
|1|0|+1|G|.000042651300463075205|.00109786987|
|1|0|+1|H|.000046649292705141524|.00029154|
|2|1|+1|G|.00006697611408192516|.000114039760|
|2|1|+1|H|.00008784353416151628|.00016122|

Absolute action discrepancies .00021457,.0020219,9.56638593e-5,.0004824,9.36585397e-5,.00050566; first derivative maxima .00030662,.00171494,.000199875032,.00045298,.000110638310,.00045039; pure second derivative maxima .00065676,.00181857,.00111819440,.00046687,.000186331173,.0002518 (printed precision). All these and all relative action/mixed derivative discrepancies decrease vs 151. Third comparison shows consistent trend, not an exact equality or proof of convergence. No reference coefficients in optimization. Relative discrepancy of geometric compression ~.00353%. Reproduce from /tmp/klin152 with previous environment: python ../klin148/resolution.py transport.npz 64 > audit64.log; python ../klin150/compare.py transport.npz ../klin140/bronze/phase3_64_100.0.npz > compare.log. Both scripts exited0. No new spectrum or silver refinement. Next: check curvature estimation sensitivity to directional increment; improve numeric noise and convergence rate before raising degree further.
