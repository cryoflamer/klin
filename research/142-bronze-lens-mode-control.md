# 142. Spectral control of the bronze lens cycle

2026-12-03. Continuation of 141. NUMERICAL. No manuscript edits.

## Spectrum at the last independent lens checkpoint

Use actual /tmp/klin141/refine/phase3_48_1000.0.npz, n48, R=1.05, m3. Unchanged scripts/140/spectral.py; no optimization, no standard-map coefficients. Cycle coefficient residual .027157408527713197, Lambda40.20089752169243. Independent phase grid N13 span .78 offset .23, counts69/127/112, max defects 1.8133257636887556e-5,7.772565404406961e-5,.00019455905946386132. 19x19 action discrepancies G .01136192,H .05125526; mixed .0171792,.04354501.

|ambient eigenvalue|phase1 commutator tangent RMS|phase2|phase3|
|--|--:|--:|--:|
|1971.3473644912617|.9086062731511187|14.126141519953023|157.73241432170104|
|35.756255907765016|.0006490746170962324|.002658470164078059|.006467694930371335|
|.18673982903432476 ± .3824987720309888i|.1726628885333305|.1755747195677723|.06064763087819273|
|-.2283721847807608|.4984747357398886|.5819236838952747|.13487322681898312|

Max algebraic residual3.88e-10. Compare standard-map 140 1961.40026759 and37.40215646. The largest direction violates sampled commutation much more than second; this is NOT a proof of the physical restricted spectrum or that accumulated error is solely in this direction. Away from exact fixed point eigenvalues describe local derivative of the reflected three-step algorithm. Reproduce: from /tmp/klin142 OPENBLAS_NUM_THREADS=1 PYTHONPATH=/tmp/klin139:/tmp/klin138 python /tmp/klin140/spectral.py 3 48 /tmp/klin141/refine/phase3_48_1000.0.npz > spectrum.log. Existing script 140 exact blob762d4a3309a0c42e6e7026c29334e2f0fe53e2cb. Next explicitly test low-rank correction and quantify remaining errors.


## Explicit rank-one and rank-two mode correction

Same input pair, fixed train grids N11 span .75 offset .5 and independent holdout N13 span .78 offset .23. Counts43/99/93,69/127/112. Let f=R^3_reflected(v)-v, L the derivative, g sampled phase commutator over all phases, D its derivative including phase propagation. For normalized real right eigenvector u, least-squares commutation correction a=-<Du,g>/||Du||². This is a directional correction, NOT an oblique spectral projection or decomposition of f; nonnormal eigenvectors need not be orthogonal. For two modes solve min ||g+D U a||, or min ||f-(I-L)U a||²+1000²||g+D U a||². Test full and damped corrections using unchanged Cycle and fixed grids. Accept only reduction in cycle norm and holdout max.

Base ||f||=.027157408527713197, ||g||=.0009451113146224683, max train=.0001932199519527611, max hold=.00019455905946386132, Lambda40.20089752169243. Arnoldi seed142, two largest eigenvectors. Largest eigenvalue1971.34736449129, a=-2.3458879406317842e-7 in actual eigenvector orientation, predicted commutator norm ratio .850474621741388, cycle norm ratio .9871763809865429. Second eigenvalue35.7562559081301, a=-.0016075452227843053, ratios .9846913301969371 and2.9459999682863858. Thus largest mode accounts for only ~27.67% of squared sampled commutator norm by orthogonal projection onto its image. No claim of true dynamical mode decomposition.

Rank-one full nonlinear trial accepted: ||f||=.026809146914067026, ||g||=.0008037901876051115, max train=.00015829266083533522, max hold=.00016059451506456046, Lambda40.2004075764365. Predicted norms .026809152267360994 and .0008037931878070497 agree closely. The dominant mode alone reduces holdout max by17.46%, cycle residual by1.28%. Local checkpoint modes1_0.npz.

Rank-two commutator-only predicted ||f||=.3783322019835852, ||g||=.000318369112384123; joint weighted predicted .307144043226313,.0003510258082849744. All trial factors1,.5,.25 for both rejected with range/twist. Do not count as improvements. Need wider correction subspace and preserve common phase domain. Reproduce in /tmp/klin142: OPENBLAS_NUM_THREADS=1 PYTHONPATH=/tmp/klin139:/tmp/klin138 python modes.py /tmp/klin141/refine/phase3_48_1000.0.npz > modes.log. Exact executed script scripts/142/modes.py blob040e93e1d0e72233d447c1eb94e034d8bda95c95. No use of standard-map coefficients in optimization.


## Follow-up constrained Newton step

Use rank-one corrected checkpoint modes1_0.npz with unchanged 139/phase.py, n48, penalty1000, Krylov40, one step. Train counts43/99/93, holdout55/118/108 (new grid as defined in 139). FD relative discrepancy1.2949836476520984e-8. Full, half and quarter trials rejected by combined merit/holdout; accepted 1/8 trial:
- cycle residual .026809146914067026 -> .023769952526158593;
- max train .00015829279517842743 -> .00015536051862818923;
- max holdout .00015934554314533944 -> .00015606593674755143;
- Lambda40.20088368047951; residues [-.20622508385175015,-.20421405889019256,.1994265811953729].
Actual checkpoint /tmp/klin142/phase3_48_1000.0.npz. Reproduce OPENBLAS_NUM_THREADS=1 PYTHONPATH=/tmp/klin139:/tmp/klin138 python /tmp/klin139/phase.py 3 48 modes1_0.npz 1000 1 40 > refine.log. This modest improvement leaves substantial cycle residual; single-shooting derivative propagates perturbations through all three steps and is highly sensitive to leading nonphysical direction. A multiple-shooting formulation with independently varied cycle phases is a natural alternative to test.


## Multiple shooting over independent cycle phases

Let T_i denote the one-step normalized operator at alternating sign sg*(-1)^i, and J the simultaneous reflection X,Z -> -X,-Z. Instead of solving J T_2 T_1 T_0(v)=v, solve three coupled equations
v_1=T_0(v_0), v_2=T_1(v_1), v_0=J T_2(v_2).
On common regular branches these equations are equivalent at an exact solution. The block derivative L(a,b,c)=(J DT_2 c, DT_0 a, DT_1 b); L^3 block diagonal with monodromies. For a nonzero monodromy eigenvalue mu the corresponding block eigenvalues are its three cube roots (derive by propagating eigenvectors between phases). Thus dominant modulus ~12.54 rather than ~1971, but this is not by itself a bound on nonnormal amplification or condition number. Direct phase commutator derivative now acts separately on each phase rather than propagating through the preceding steps.

Start from actual accepted 142 phase3_48_1000.0.npz and its first two exact autonomous outputs, n48,R1.05, m3. Fixed train43/99/93, hold69/127/112 as modes.py. Weight100,Krylov60, Tikhonov 1e-3. Directional finite-difference check seed143, eps1e-7, relative discrepancy3.504240736670127e-8. Initial block norm .023769952526158593, train commutator L2 .0007433419628402752, holdout max .00015693501723412773. Linear model predicts block norm .0030676285444702083, train L2 .000023585496350299578, step norm .04292547330594961. Full and half steps rejected due to range/twist. Quarter accepted:
block norm .018003831020630075; train L2 .0005412135278996062; holdout max .00011803631766083011. Individual matching norms [.017994333610648738,.0003848809612709239,.00044017720719058444]. Checkpoint multiple.npz verified present, finite array shape(3,4802). Direct recomposition from the first phase, on the same holdout, gives residual .0276678695541742, holdout .00016321777445205132, Lambda40.16028155657051. This is WORSE than the direct baseline; accept only as a block-system iterate, not a better single-pair cycle. Execution timed out after printing direct diagnostic; saved checkpoint and log read back. No further block refinement attempted. The block method is promising for reducing separate matching defects but remains unvalidated as a convergent solution procedure.

Reproduce: from /tmp/klin142 OPENBLAS_NUM_THREADS=1 PYTHONPATH=/tmp/klin139:/tmp/klin138 python multiple.py phase3_48_1000.0.npz 100 60 > multiple.log. Exact executed script scripts/142/multiple.py blob6cbfcee12abcdfa947913bd81f01691e94502c3b. Future work: allow restart from all three independently optimized phases, relinearize and reduce every matching defect before claiming direct-cycle improvement; use fixed common-domain controls and compare exact recomposition. No silver refinement, no standard-map coefficient use, no manuscript edits, no universality proof.
