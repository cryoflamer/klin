# 140. Common-domain metallic phase refinement

2026-12-03. Continuation of 139. NUMERICAL, not a continuum or restricted-spectrum proof. No manuscript edits.

## Silver degree56 refinement

Previous local checkpoints are present (/tmp/klin139). Zero-pad phase2_48_100.0.npz to n56 (R=.95), use unchanged 139/phase.py with weight100, Krylov40, one accepted full step. Train counts61/93, holdout63/112, directional FD error4.548688480353096e-9.

|step|cycle coefficient residual|max train phase defect|max holdout phase defect|Lambda|
|--:|--:|--:|--:|--:|
|0|1.639603282298216e-5|6.671322605455998e-8|2.4944837347107285e-7|14.870264026180914|
|1|4.940363627190732e-6|5.299196381702842e-8|1.8300035313500995e-7|14.870697917906101|

Final residues -.2319205586503257,+.22743364634785398. Both objectives improve; remaining residual is not yet at m4 level. No standard reference target fitted. Reproduce from separate directory /tmp/klin140/silver: OPENBLAS_NUM_THREADS=1 PYTHONPATH=/tmp/klin139:/tmp/klin138 python /tmp/klin139/phase.py 2 56 /tmp/klin139/phase2_48_100.0.npz 100 1 40 > refine.log. Checkpoint phase2_56_100.0.npz. Python3.13.5, same algorithm as139. No new spectrum or independent lens comparison yet.


## Bronze degree64 refinement

Zero-pad phase3_56_100.0.npz from 139 to n64, R=1.05. Unchanged phase.py, weight100, Krylov30, one accepted full step. Train counts99/93/43, holdout118/108/58. Directional FD relative error1.1697396571111727e-8. New run resamples fixed phase points at its own starting pair; hence initial phase defect not identical to previous run.

|step|cycle coefficient residual|max train phase defect|max holdout phase defect|Lambda|
|--:|--:|--:|--:|--:|
|0|9.371857449194129e-7|1.0285145624067127e-8|1.029248197781385e-8|40.174584155051484|
|1|2.8403517506814673e-7|2.0341754114472366e-9|2.619146260984806e-9|40.17453159641947|

Final residues -.20524535067320107,+.20223001947892538,-.20524668859693365. No target fit. Reproduce in /tmp/klin140/bronze: OPENBLAS_NUM_THREADS=1 PYTHONPATH=/tmp/klin139:/tmp/klin138 python /tmp/klin139/phase.py 3 64 /tmp/klin139/phase3_56_100.0.npz 100 1 30 > refine.log. Checkpoint phase3_64_100.0.npz.
