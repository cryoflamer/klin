# 143. Continuation of independent bronze cycle phases

2026-12-03. NUMERICAL. Continuation of 142, no manuscript edits. Restart from actual three-phase checkpoint /tmp/klin142/multiple.npz (not recomposed from phase zero). Same n48, R1.05, reflected three-step block operator, penalty100, Krylov60, Tikhonov1e-3. Use 142 analytic derivative already checked by finite differences. Resample train/holdout on restart with same parameters, counts43/99/93 and69/127/112; within run grids fixed.

|quantity|before|after|
|--|--:|--:|
|block residual L2|.018003831020630075|.013675696234976211|
|train commutator L2|.0005412940234442289|.00040485903355839893|
|holdout max phase defect|.00011795761207400446|.0000892522056875622|

Linear predicted block residual .0022463986262757905, train .00002664698313227574, step norm .07216376441391324. Full and half trials rejected range/twist; quarter accepted, matching defects [.013653552059337172,.00043651892008002887,.0006439215066485022]. Direct recomposition could not pass range/twist on holdout. This is a block-system improvement ONLY, not an improved direct cycle. Checkpoint /tmp/klin143/restart.npz. Reproduce: OPENBLAS_NUM_THREADS=1 PYTHONPATH=/tmp/klin139:/tmp/klin138 python restart.py /tmp/klin142/multiple.npz 100 60 > restart.log. Script scripts/143/restart.py, blob6c2bf7901159733912b075d73d4d460857c53d98. No standard-map coefficients in optimization.


## Stronger Tikhonov regularization

Restart from step2.npz (copy of restart.npz above), same solver with Tikhonov coefficient raised from 1e-3 to 0.1 (squared penalty in objective 0.01). Same grid counts, resampled at restart. Linear predicted block norm .0020086286344365954, train L2 .000022421151180375247, correction norm .009448487481644034. Full step accepted:
|quantity|before|after|
|--|--:|--:|
|block residual|.013675696234976211|.002006068760466593|
|train commutator L2|.00040492975257937225|.00017918376011442878|
|holdout max|.00008922476116479672|.00006791946999584741|

Matching defects [.0013845971202863276,.0008046974458785913,.0012081658440840214]. BUT direct reflected three-step recomposition has coefficient residual .0948546165805552, Lambda40.0541381201334 and fixed holdout range/twist rejection. Thus the much smaller block residual is not sufficient to establish improvement of the direct cycle. Keep as independent-phase iterate only. Reproduce: same environment, python ridge.py step2.npz 100 60 > ridge.log. Checkpoint ridge.npz; script scripts/143/ridge.py blob c2cd1105cd88dbc62e4a271885d8f903a1f9a2d0.


## Why small block residual is insufficient; hybrid control

Define e1=T0(v0)-v1, e2=T1(v1)-v2, e0=J T2(v2)-v0. On compatible smooth branches, the direct cycle residual is exactly
d=e0+J[T2(T1(v1+e1))-T2(v2)].
If derivative norms are bounded by L1,L2 on the relevant connecting segments, then ||d|| <= ||e0||+L2(||e2||+L1||e1||). Formally to first order in matching errors, d=e0+J DT2(v2)[e2+DT1(v1)e1]+O(||e||²), assuming bounded second derivatives. This explains why a small block residual alone does not control the direct cycle without amplification bounds. No numerical bound L1,L2 was computed.

Add exact d(v0) to objective, with its analytic derivative C.tangent(u0)-u0, C the direct reflected three-cycle. Preserve independent local phase train and holdout grids, no use of reference standard-map coefficients. Krylov40, weight100, Tikhonov0.1. From ridge.npz, direct base .0948546165805552, block base .002006068760466593, train L2 .00017984584102108967, holdout max .0000683663119114275 (resampled at restart). Linear predicted block .0017283412667099005, train .000015083760068586587, direct .0021791064957653056, correction norm .02012284292058228. Full and half trials rejected range/twist. Quarter accepted:
|quantity|before|after|
|--|--:|--:|
|block residual|.002006068760466593|.0017768790382521986|
|direct residual|.0948546165805552|.07098259785004331|
|train commutator L2|.00017984584102108967|.0001356553755321121|
|independent phase holdout max|.0000683663119114275|.00005307501505558143|

Matching defects [.0013226483817374499,.0006084002645724159,.0010186999032765138], direct Lambda40.07647854156653. Direct composition exists on its collocation grid but fails fixed phase holdout range/twist. Direct residual remains worse than 142 single-pair baseline .02376995. Thus neither hybrid nor plain multiple shooting yet establishes converged physical lens cycle. Save both independent phase checkpoint and previous single-pair checkpoint; do not replace the latter with the former. Reproduce: same environment, python hybrid.py ridge.npz 100 40 > hybrid.log. Checkpoint /tmp/klin143/hybrid.npz. Script scripts/143/hybrid.py blob0b4f66643ec09a47d2241881130d9a51670b2dcb. Future: explicitly control transported matching defects or continue hybrid with common-domain trust region. No silver refinement, no manuscript change.
