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
