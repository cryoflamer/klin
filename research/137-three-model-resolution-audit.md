# 137. Three-model resolution audit of the fourth metallic cycle

2026-12-03. Continuation of 131,134,136. NUMERICAL: cross-resolution evaluation of independently optimized candidates. OPEN: continuum fixed cycle and physical restricted spectrum. No manuscript changes.

Read the three degree56 checkpoints from 131,134,136. Zero-pad coefficients to degree64, R=.95; align wedge by X,Z -> -X,-Z and sign flip as 136. No reoptimization or physical data in this test. Evaluate both stationary palindromic compositions on new Lobatto grids using 129 derivative. Same 19x19 uniform independent grid [-.9,.9]^2 for action/jet differences, 12x12 endpoint constraint grid [-.76,.76]^2 as 129, unique detected regular join. Arnoldi k=5, seed137 normal starting vector, tol1e-9. All runs completed. 
|model|coefficient residual n56 (previous)|n64 (same pair)|Lambda n64|physical candidate mu n64|
|--|--:|--:|--:|--:|
|standard|4.02716424e-7|5.690610981666696e-7|92.14003453686364|18.199310496328486|
|lens|2.85899746e-7|5.382194500165305e-7|92.13978980442398|18.198924479589685|
|wedge|1.81951881e-7|5.35337664345717e-7|92.140649443719|18.200800105210416|

|model|max G,H cycle action error|max G,H mixed error|composition defect input,intermediate|
|--|--|--|--|
|standard|3.85481e-7,8.34492e-7|6.13363e-6,2.13686e-5|8.39101e-10,1.65575e-9|
|lens|2.43316e-7,9.21352e-7|1.01605e-5,3.00961e-5|9.21415e-10,8.24427e-10|
|wedge|2.46563e-7,8.91674e-7|7.29121e-6,1.09365e-5|1.00866e-9,4.74409e-10|

36/54 eligible endpoints each. Max stationary chain extent .790711,.583221, max stationary residual 2e-11; not interval regularity. Largest eigenvalues 389.293816502,389.291187784,389.297144121; near-unit 1.0000125301,.9999984880,1.0000131655; next .8185443118,.8185516744,.8185506383; small positive .046982009,.046748774,.046680552. Input RMS commutation tangent of physical candidate 4.13951e-8,6.98648e-8,7.01729e-8; largest .375418 for each. Small mode tangent 1.19200e-6,8.35780e-7,1.65619e-6. Max algebraic Arnoldi residual1.25e-9; not a continuum bound. Small eigenvalues remain resolution sensitive. New residuals are slightly larger than prior collocation residuals, but main scales and candidate eigenvalue are robust under zero padding; this is not a newly optimized n64 solution.

Reproduce: scripts/137/audit.py (blob1e72103f134b1183d20e35a1363e46483049a16e), OPENBLAS_NUM_THREADS=1 python audit.py 64 /path/to/constrained56_100.0.npz 1 std64_seed.npz (similarly lens and wedge checkpoints, distinct output paths). Actual local /tmp/klin137. Float64, same libraries as 136. Checkpoints generated in earlier scripts; do not mix the three. No external data or manuscript change.


## Recovered completed degree64 refinement runs

After the interrupted response, inspected actual local /tmp/klin137/{std,lens}/refine.log and corresponding constrained64_100.0.npz checkpoints. Both independent runs completed two accepted full steps of 130 constrained.py with Krylov dimension40, penalty100, starting from their own n64 padded seeds. Train counts39/61, holdout36/54. Wedge directory has no refinement log or checkpoint; its earlier cross-resolution audit is complete, but its new refinement is not counted.

|model|step|coefficient residual|max holdout gradient defect|Lambda|
|--|--:|--:|--:|--:|
|standard|0|5.690610981666696e-7|1.655751202811473e-9|92.14003453686364|
|standard|1|7.425559195338173e-8|4.3199885335631905e-10|92.13956037112314|
|standard|2|5.519051572290015e-8|3.821233607315122e-10|92.13938082909715|
|lens|0|5.382194500165305e-7|9.214149998548748e-10|92.13978980442398|
|lens|1|7.115339947969917e-8|5.683007675560958e-10|92.1395803357757|
|lens|2|5.9462763191366695e-8|4.773160477977711e-10|92.13941256198781|

Final residues standard -.1810349999838432,+.17924046458737564; lens -.18103520345323462,+.1792405978700741. Off-grid max G,H cycle action errors standard 5.44361606e-8,9.03727431e-8, lens 5.72264330e-8,1.05649122e-7; mixed errors standard1.61673888e-6,2.64308137e-6, lens1.94306751e-6,2.82319570e-6. Direct phase-space P defects standard1.76538117e-10,4.89272511e-10; lens2.40246822e-10,2.23507657e-10, on9 and25 admissible points respectively. New Lambda relative difference ~3.44e-7 (fraction). No new Arnoldi spectrum on refined n64 checkpoints, no independent n72+ audit yet. Reproduction: in separate working directories run OPENBLAS_NUM_THREADS=1 PYTHONPATH=../126:../129:../125 python /path/to/130/constrained.py 64 /path/to/137/std64_seed.npz 40 100 2 (and lens64_seed.npz), using absolute PYTHONPATH entries if working outside scripts directory. No new solver modifications. Completed runs recovered from local logs, not rerun. Next complete wedge refinement, audit all three refined pairs at higher degree and compare functions/spectra. 


## Completed wedge degree64 refinement

Run in /tmp/klin137/wedge: OPENBLAS_NUM_THREADS=1 PYTHONPATH=/tmp/klin126:/tmp/klin129:/tmp/klin125 python /tmp/klin130/constrained.py 64 ../wedge64_seed.npz 40 100 2. Two accepted full steps, counts39/61 train,36/54 holdout. No change to solver.
|step|coefficient residual|max holdout gradient defect|Lambda|
|--:|--:|--:|--:|
|0|5.35337664345717e-7|1.0086576573975492e-9|92.140649443719|
|1|1.1171965523212671e-7|4.253153385036512e-10|92.14017938147758|
|2|8.244120145201619e-8|4.4494918860493726e-10|92.13993233612645|
Final residues -.18103840341650906,+.1792417893248354. Off-grid max G,H action errors 7.56096480e-8,1.24389633e-7; mixed errors 2.58894616e-6,4.37596635e-6; pure second derivatives 1.07874813e-5,1.53812545e-5. Direct P commutator maxima 3.23949978e-10,2.02666217e-10 on9/25 admissible points. Checkpoint constrained64_100.0.npz and refine.log generated. No continuum certification.


## Degree72 independent audit of all three refined degree64 pairs

Apply existing audit.py with n=72 to std/lens/wedge/constrained64_100.0.npz, zero-pad (no reoptimization). All three completed; combined command timed out before wedge, which was rerun separately and completed. Same R=.95, 19x19 control grid, 36/54 eligible commutation endpoints and deterministic Arnoldi seed137.
|model|coefficient residual|Lambda|physical candidate mu|max commutation-gradient defect input/intermediate|
|--|--:|--:|--:|--|
|standard|5.5491259923468026e-8|92.13938073569864|18.19777506896178|3.821233607315122e-10,3.02659119988391e-10|
|lens|6.012213991680099e-8|92.13941255704373|18.19785326610944|4.773160477977711e-10,7.580625016601061e-11|
|wedge|9.260912329391371e-8|92.13993223708573|18.19909569205055|4.449491886049373e-10,1.1989453874150513e-10|

|model|max G,H action discrepancy|max G,H mixed derivative discrepancy|max G,H pure second discrepancy|
|--|--|--|--|
|standard|5.92938430e-8,8.84238034e-8|1.77682585e-6,2.60258645e-6|6.86946629e-6,1.11280797e-5|
|lens|6.51182750e-8,9.71054455e-8|2.06230603e-6,2.77032540e-6|7.06356791e-6,1.25963553e-5|
|wedge|8.42839858e-8,1.22328814e-7|2.98514826e-6,4.31922987e-6|1.05276519e-5,1.53558290e-5|

Other eigenvalues (ambient derivative, not restricted spectrum):
|mode|standard|lens|wedge|
|--|--:|--:|--:|
|largest|389.2877864945066|389.2878517971637|389.29121007756083|
|near unit|1.000000419010145|1.0000022032211662|.9999988084716496|
|next|.818535616420722|.8185332521198724|.8185435070565155|
|small positive|.046743861260018664|.04641846182289679|.04669386675259128|

Physical candidate input RMS commutation tangent 3.706698913915921e-8,3.542405575153638e-8,5.109052632116213e-8; largest ~.375418, small positive 7.532326500058557e-7,6.582652595021148e-7,4.5011768286765e-7. Max Arnoldi residual3.19e-9, max chain extent .790709, max stationarity residual2e-11. No continuum bounds. Cycle residuals remain below 1e-7 on higher resolution; not evidence for arbitrarily high precision or exact uniqueness. Reproduce from /tmp/klin137: OPENBLAS_NUM_THREADS=1 python audit.py 72 std/constrained64_100.0.npz 1 std72_seed.npz (repeat lens/wedge in distinct calls). Actual logs {std,lens,wedge}72_audit.log. No new solver changes.


## Pairwise function comparison after degree64 refinement

Recompute first step of each independently refined pair at n64, align sign using audit.py, compare both phases on identical 19x19 uniform [-.9,.9]^2 grid. Per function relative action discrepancy = max absolute difference / max absolute value of first named reference; mixed derivative difference is independent of endpoint gauge. No fitting. Results:
|reference / other|phase|relative G|relative H|max mixed G|max mixed H|
|--|--:|--:|--:|--:|--:|
|standard / lens|1|2.64764700e-7|7.99141059e-7|2.33622477e-6|1.27008271e-5|
|standard / lens|2|2.26392052e-7|4.63723565e-7|3.80168442e-6|1.41515302e-6|
|standard / wedge|1|2.48716720e-6|7.54581226e-6|9.45886890e-6|1.37360728e-4|
|standard / wedge|2|3.63159721e-6|9.69694705e-6|1.35674854e-4|2.64015698e-5|
|lens / wedge|1|2.22240191e-6|6.74666581e-6|8.47321839e-6|1.24659901e-4|
|lens / wedge|2|3.40520532e-6|9.23322777e-6|1.31873169e-4|2.57579675e-5|

All four relative action discrepancies decreased from n56 for each comparison (134,136); mixed derivative discrepancies need not decrease monotonically for every component. Max absolute action differences standard/lens phase1 (5.56483177e-7,2.10527591e-5), phase2 (3.44678007e-7,3.46599856e-6); standard/wedge phase1 (5.22753489e-6,1.98788645e-4), phase2 (5.52904431e-6,7.24776722e-5); lens/wedge phase1 (4.67105171e-6,1.77735885e-4), phase2 (5.18436630e-6,6.90116736e-5). H includes large linear term; relative action agreement is not a derivative norm. All values are sampled, not certified uniform bounds. Reproduce from /tmp/klin137 with model subdirectories as above, OPENBLAS_NUM_THREADS=1 python compare.py 64. Executed script saved as scripts/137/compare.py blob e42dc353ebdc178608f2cc7a668225f8b2806383, output compare64.log. Degree72 is an audit, not an independent optimization at that degree. These results support a shared finite-dimensional cycle but do not demonstrate exact uniqueness, convergence of polynomial approximants or a restricted physical spectrum. The small positive mode remains resolution-sensitive. No manuscript edits. Next research choice: retain m4 as numerical benchmark, generalize stationary composition and phase selection for other metallic classes, with separate physical admissibility checks. Do not assume all classes share the m4 two-cycle symmetry.
