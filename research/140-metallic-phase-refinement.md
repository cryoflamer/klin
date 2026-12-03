# 140. Common-domain metallic phase refinement

2026-12-03. Continuation of 139. NUMERICAL, not a continuum or restricted-spectrum proof. No manuscript edits.

## Silver degree56 refinement

Previous local checkpoints are present (/tmp/klin139). Zero-pad phase2_48_100.0.npz to n56 (R=.95), use unchanged 139/phase.py with weight100, Krylov40, one accepted full step. Train counts61/93, holdout63/112, directional FD error4.548688480353096e-9.

|step|cycle coefficient residual|max train phase defect|max holdout phase defect|Lambda|
|--:|--:|--:|--:|--:|
|0|1.639603282298216e-5|6.671322605455998e-8|2.4944837347107285e-7|14.870264026180914|
|1|4.940363627190732e-6|5.299196381702842e-8|1.8300035313500995e-7|14.870697917906101|

Final residues -.2319205586503257,+.22743364634785398. Both objectives improve; remaining residual is not yet at m4 level. No standard reference target fitted. Reproduce from separate directory /tmp/klin140/silver: OPENBLAS_NUM_THREADS=1 PYTHONPATH=/tmp/klin139:/tmp/klin138 python /tmp/klin139/phase.py 2 56 /tmp/klin139/phase2_48_100.0.npz 100 1 40 > refine.log. Checkpoint phase2_56_100.0.npz. Python3.13.5, same algorithm as139. No new spectrum or independent lens comparison yet.
