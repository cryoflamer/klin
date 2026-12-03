# 131. Resolution audit of the candidate metallic two-cycle

2026-12-03. Continuation of 130. NUMERICAL: resolution audit, not a new fixed point proof. No manuscript changes.

## Cross-resolution control

Use the saved degree48 candidate constrained48_100.0.npz from 130, R=.95. Embed the same pair in degree56 and64 by zero padding (do NOT reoptimize). Recompute both cycle steps on the higher-resolution Lobatto grids, independently of degree48 collocation. Compute coefficient residual, 19x19 uniform grid [-.9,.9]^2 for action and derivative discrepancies, and Arnoldi eigenvalues of 129 analytic derivative. Sampled commutation-gradient tangent diagnostic as 129. The degree48 values below are from 130 (17x17 grid there, not identical). All new steps run only on polynomial data. 
|degree|cycle residual norm|max action discrepancy G|H|Lambda|physical-mode candidate eigenvalue|
|--:|--:|--:|--:|--:|--:|
|48|3.02917844e-7|3.28381166e-7|4.38334086e-7|92.1397193199|18.1980475549|
|56|4.49407403e-6|9.15286304e-7|8.32378439e-6|92.1397046525|18.1983738935|
|64|4.97334699e-6|9.86623884e-7|9.22532485e-6|92.1397030730|18.1983644821|

Thus the degree48 residual is optimistic due to collocation; re-evaluation exposes an unresolved tail. The leading physical candidate is much more robust than the full residual. The large eigenvalue at n56 and64 is 389.292319708 and389.292294851, respectively; near-unit mode 1.00003293 and1.00003497; next .81851418,.81852150. Small positive candidate .04655790,.05115535 is NOT yet stable under resolution. Max Arnoldi residual for n64 2.32e-9, not a bound on infinite-dimensional spectrum. Input RMS linearized composition defect of physical candidate 3.69e-8 (n56),2.76e-8 (n64); for large mode .375418,.375418. Max sampled gradient composition defects n64 input5.403e-9, intermediate7.096e-9 (36/54 eligible endpoints). Max n64 mixed derivative cycle differences G1.0803e-5,H1.4560e-5; pure second derivatives G2.6794e-5,H6.6462e-5. Max chain extent .790708,.583220; no extrapolation in this experiment. Input residue -.181041128058; intermediate .179240559239. This is not a comparison of independently optimized solutions. Reproduction: scripts/131/resolution.py, input checkpoint from 130, OPENBLAS_NUM_THREADS=1 PYTHONPATH=../126 python resolution.py /path/constrained48_100.0.npz 56 .95 (and64). Local /tmp/klin131. Same software stack as 130. 
