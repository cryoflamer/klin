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
