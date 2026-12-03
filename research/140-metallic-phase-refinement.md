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


## Independent bronze degree72 audit and direct phase tangent spectrum

Zero-pad the n64 refined candidate to n72, no reoptimization. Coefficient residual5.593529505657508e-7, Lambda40.17453266180447. New independent phase grid N13 span .78 offset .23, common-domain counts127/112/72, max discrepancies 7.436103954816531e-10,7.684123337625692e-10,1.514156355852947e-9. Independent 19x19 endpoint grid [-.9R,.9R]^2 max action G4.02224420e-7,H1.15312709e-6; mixed G8.52650781e-6,H3.13117595e-6; pure second G1.92436747e-5,H2.16305323e-5. Arnoldi k5, seed140,tol1e-9,max150. Direct phase commutation tangent RMS measured at all three phases:
|ambient eigenvalue|phase1 RMS|phase2 RMS|phase3 RMS|
|--|--:|--:|--:|
|1961.4002675932652|1.1934467566|13.2959998264|151.4915216701|
|37.40215645589205|5.69453176e-7|2.00481065e-6|5.45136127e-6|
|.190916757487 ± .405128300235i|.5055736988|.1834876507|.2230292596|
|-.214689024512|.7776854727|.1705455319|.1354947473|
Max eigenpair residual1.923e-8. The second mode is nearly tangent on sampled common domains, much smaller discrepancy than first mode, but not certified restricted spectrum. No physical stable eigenvalue isolated. Reproduce from /tmp/klin140: OPENBLAS_NUM_THREADS=1 PYTHONPATH=/tmp/klin139:/tmp/klin138 python spectral.py 3 72 bronze/phase3_64_100.0.npz > bronze72.log. Exact script scripts/140/spectral.py blob762d4a3309a0c42e6e7026c29334e2f0fe53e2cb. n72 residual increases modestly, unlike 139 n48->56 audit. No independent n72 optimization.
