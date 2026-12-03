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
