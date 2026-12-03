# 139. Silver and bronze cycle audit and refinement

2026-12-03. Continuation of 138. NUMERICAL, not a continuum cycle or restricted spectral theorem. No manuscript changes.

## Bronze spectrum and cross-resolution audit

Use the actual saved root3_48.npz from 138, R=1.05; independently recompute reflected three-cycle at n48 and zero-padded n56. No optimization in this experiment. Fixed 12x12 uniform grid [-.76,.76]^2 for regular joins of both orders (41-point scan as 138), counts66/68/58. Independent 19x19 grid [-.9R,.9R]^2 for cycle jets. Arnoldi k=5, starting vector seed139, tol1e-9, max150. 
|n|coefficient residual|Lambda|physical candidate mu|delta=mu^(1/3)|
|--:|--:|--:|--:|--:|
|48|1.4808736294617603e-6|40.17439514428395|37.402332642687036|3.344256368595328|
|56|2.038883744096636e-5|40.174447431847774|37.39933258110707|3.34416695 (rounded)|
Independent composition-gradient defect maxima per phase n48: 5.230025394986626e-7,7.927741330071569e-8,8.970666487417844e-8; n56:5.230025394986626e-7,2.669966381319e-8,6.149646375464002e-8. The denser grid finds larger defects than 138 holdout; not a uniform bound. Max G,H cycle action errors n48 1.62718717e-6,1.14901168e-6; n56 9.08080092e-6,3.74622900e-5. Max mixed n48 2.10371006e-5,2.72045840e-5; n56 5.74970999e-5,2.13065039e-5. Raw reversal defect per phase n48 6.95790e-9,7.30795e-8,2.51546e-7; n56 6.95787e-9,7.85578e-8,7.82490e-8. 
|ambient eigenvalue|n48|n56|
|--|--|--|
|largest|1961.3722858302506|1961.3788643923783|
|candidate|37.402332642687036|37.39933258110707|
|complex pair|.1908135918 ± .4048602779i|.1909102637 ± .4050066146i|
|negative|-.2145061912201554|-.21476430212712286|
Largest eigenvector sampled commutation tangent RMS across phases n48 43.79024,9.94592,88.59150; physical candidate .000457415,.00000941672,.00001731256. At n56 largest43.79084,9.94606,88.59264; candidate .000596021,.00000699865,.00001234203. Remaining modes strongly violate sampled constraints at first phase. Algebraic eigenpair residual max1.33e-8. Tangency is not exact; no physical stable eigenvalue isolated. Bronze ambient spectrum differs substantially from even classes, so do not assume a universal five-mode pattern. Resolution audit shows hidden residual tail despite very robust leading scales. 94 action-gap derivative reference delta3=3.3442326199, not an exact limit. 

Reproduce in /tmp/klin139: OPENBLAS_NUM_THREADS=1 python audit.py 3 48 /tmp/klin138/root3_48.npz > bronze48.log; same with 56 > bronze56.log. scripts/139/audit.py blob1e7c2450bf92c264296fc1586f875701bbbd6836, actual code. Python environment as 138. No new exact orbit computation or physical billiard test yet.


## Domain/branch counterexample to endpoint-only constraint selection

Attempted wider training 13x13 [-.8,.8]^2, same holdout as above, Krylov40 penalty100 at padded bronze n56 (refine.py). Counts73/81/67 and66/68/58. Initial max train defect .7048965479119036 despite holdout5.230025394986626e-7. Three rejected trial factors (1,.5,.25) due to changed detected regular joins, timeout before any accepted step. No new checkpoint. Inspect all points with branch.py: only offending large defect is phase0 x=.8,z=-.8. Refine root detection with 1001 samples, both orders. In A then B order two stationary joins y=-1.04519668760694 (internal Hessian -.16663509631) and -.920172908189638 (Hessian+.36937471228). In B then A order y=+.92017290818963 (Hessian+.36937471228) and+1.04519668760695 (Hessian-.16663509631). Both bonds negative mixed in all four roots. Positive-Hessian join selection yields endpoint gradients (2.63467835921886,-3.33957490713092) and (3.33957490713094,-2.63467835921884): these correspond to DIFFERENT starting momenta. Independent phase forward inversion with 1001 samples (match.py): for x=.8,p=-2.634678359218939, the reversed first map has p+H_X(x,Z) range [.35900999523818466,6.835199914590398], mixed maximum -2.6451307548117944, no zero detected on [-1.05,1.05]. For x=.8,p=-3.339574907130842 the other first map has p+G_X range [-3.533022783833407,-.32005643990308696], mixed maximum -.6060350410685535, no root detected. Thus the large endpoint gradient discrepancy is not a valid same-input phase commutator on the common sampled local domain. The negative-Hessian joins have matching endpoint gradients to ~6.6e-10, but are excluded by the minimum-branch criterion. No global proof of root exclusion from sampled scan. Do not constrain incompatible endpoints to force equality. All other 13x13 selected points max phase0 gradient defect3.27846e-8; phases1,2 maxima2.56989e-8,6.48943e-8. This is a significant domain selection flaw of the earlier endpoint-only rule. Next define and differentiate the direct phase commutator at fixed phase points where both compositions are locally defined; select by feasibility, not by small discrepancy. 

Reproduction: in /tmp/klin139 OPENBLAS_NUM_THREADS=1 python refine.py 3 56 /tmp/klin138/root3_48.npz 100 1 40 (interrupted); python branch.py > branch.log; python match.py /tmp/klin138/root3_48.npz 56. Source blobs refine.py 5b30d8736c256999e9eb63c9bb0145093cde48ab, branch.py 5ee436326374f675765618e4ac4a123044096142, match.py 5795c3dc5067e5a17066ccc70d0c3b9ea5bb559b. Exact source readback verified. 


## Direct same-input phase commutator and first silver refinement

For a type-I generator S with p=-S_X(x,z), P=S_Z(x,z), variation S→S+epsilon D and input variation (dx,dp) give exactly the differential dz=-(D_X+S_XX dx+dp)/S_XZ, dP=D_Z+S_XZ dx+S_ZZ dz. Chain this formula in both orders at fixed initial (x,p) to obtain derivative of the direct phase discrepancy (z_AB-z_BA,P_AB-P_BA). This eliminates the unmatched endpoint branch selection in the preceding counterexample. Select initial x uniform in [-span,span] and momentum inside intersection of the two first-map ranges at x, sampled uniformly with fractional offset; retain only points for which both two-step compositions succeed. Each forward solve brackets within [-.98R,.98R], checks negative mixed derivative (<-1e-7) on 17 nodes, Brent xtol1e-14, input x interior. This is sampled regularity, not a rigorous domain certificate. Keep all selected phase points fixed during each refinement, reject trials failing any forward solve. Train N11 span .75 offset .5, independent hold N12 span .76 offset .37, both across all cycle phases. Same 138 penalty objective with direct phase commutator replacing endpoint gradient defect, additionally require nonincrease of holdout max component. 

Silver n48 zero-padded 138 root2_40.npz, two-cycle, R=.95, Krylov30, penalty100. Train counts61/93, holdout63/112. Directional derivative finite difference at first phase eps1e-7 random normalized symmetric low-degree perturbation seed139 relative error3.0083325800106367e-9. One accepted full step:
|step|coefficient residual|max train phase defect|max holdout phase defect|Lambda|
|--:|--:|--:|--:|--:|
|0|1.9341759505198547e-5|1.8342368509616236e-6|1.758843476529215e-6|14.869950515775834|
|1|1.640132352495962e-5|6.62923729244369e-8|2.4929078260016446e-7|14.870264693529194|

Final residues -.2317764557299628,+.2274070283335012. Holdout phase discrepancy improves factor7.06, cycle residual factor1.18. This is not yet the accuracy of m4, no new silver spectrum or independent physical model comparison. Checkpoint phase2_48_100.0.npz. Reproduce OPENBLAS_NUM_THREADS=1 python phase.py 2 48 /tmp/klin138/root2_40.npz 100 1 30 > phase2.log. Exact executed source scripts/139/phase.py blob174e49a7e495aa312cf716b3c1896cd1711bbd3c. 


## Bronze refinement using common phase domain

Same phase.py algorithm, zero-pad 138 root3_48.npz to n56, R=1.05, reflected three-cycle, Krylov30, weight100. Train counts99/93/43, holdout118/108/58. Directional finite difference relative discrepancy1.092493861650162e-8. One accepted full step:
|step|coefficient residual|max train phase defect|max holdout phase defect|Lambda|
|--:|--:|--:|--:|--:|
|0|2.038883744096636e-5|2.64285300477507e-7|1.3670071366544967e-7|40.174447431847774|
|1|7.769429321091563e-7|2.651252885982336e-8|2.5592485131120668e-8|40.17458624515771|

Final residues -.20524890305832932,+.20222995908761995,-.20524769728021383. Cycle residual improves factor26.24, holdout phase discrepancy factor5.34. No reference scale fitted. This accepts a much smaller residual at n56 without incompatible endpoint constraints, and improves both objectives. No spectrum recomputed for refined checkpoint, no n64 audit yet. Reproduce OPENBLAS_NUM_THREADS=1 python phase.py 3 56 /tmp/klin138/root3_48.npz 100 1 30 > phase3.log; checkpoint phase3_56_100.0.npz. All logs and checkpoints local /tmp/klin139. Both new refinements are still finite-dimensional numerical candidates. Next: continue common-domain refinement, higher-resolution audit and new spectrum using direct phase tangent on all phases; physically seed independent cycles only on admissible billiard branches. No physical billiard cross-model test in this study. No analytic relation between class functions established. No manuscript edits.
