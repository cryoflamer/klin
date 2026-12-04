# 177. Independent comparison in the inversion quotient class [2,8]

2026-12-04. NUMERICAL finite-period comparisons, not proof of irrational criticality, a common limiting cycle, or a new universal constant. Continues 176. No manuscript changes, no fitting of one model to the other.

## Standard map

Use the exact ordinary standard map with kick K sin(2pi x)/(2pi), reflection kind0, lifted rational rotation p/q. Target [0;overline(2,8)] = 2 sqrt(5)-4. Successive selected convergents 8/17,17/36,144/305,305/646,2584/5473,5473/11592. Same-phase comparisons q->q_(j+2), not adjacent ratios. Residues of this selected branch alternate negative and positive. As in 168 and 171, solve the reflection-reduced stationary tridiagonal system and its differentiated equation; compute R=(2-tr J)/4 and R_K=-tr J_K/4, propagating the derivative of the matrix product.

First scan K=.3..1 in increments .05 (through q646) and .71,.715,.72,.725,.73,.735,.74 (up to q11592 where possible). Bracketed crossings then solved with float64 and Brent in run_standard.py, but determinant and crossing errors grow at long q. In particular float64 final q646->11592 mismatch -7.63e-4, slope ratio15.9506, NOT an accepted high-precision crossing. Reconstruct float64 seeds at K=.718736, store all six full hull displacement vectors at 17 significant digits. Use quad.cpp to solve the same stationary and tangent systems independently in binary128, starting from those seeds, and Newton solve R_Q-R_q=0 with analytic slope, max parameter correction1e-4, max15 crossing iterations, tolerance1e-16, orbit residual2e-32, require positive ordered hull gap. All four crossings pass. Fixed p/q arithmetic exact in integer numerator, binary128 division. The first execution of quad.cpp had a formatting bug (quadmath_snprintf with leading space in format); fixed before obtaining the recorded quad.log. No inference from unprinted values.

|q,Q|K crossing|signed residue|R_Q,K / R_q,K|
|--|--:|--:|--:|
|17,305|.7187661483074479818561711428487378|-.13487711330364248138|16.031582758580003|
|36,646|.7187339647342714555320023975423423|.13470925820152327072|16.032135439999499|
|305,5473|.7187360637287186714002622655296812|-.13347776082569043|16.030545803922733|
|646,11592|.7187359964300715274283245566059854|.13490594484456593549|16.030501304904256|

Max accepted crossing absolute difference <1.30e-20, minimum accepted hull gap >2.76e-6, max accepted reduced residual <1.30e-34, max accepted absolute determinant error <1.87e-20. These are numerical diagnostics, not forward-error or interval certification. Last two slopes differ by 4.45e-5 absolute, about2.78e-6 relative; phase distinction retained. The two latest crossing parameters differ by6.73e-8, not a rigorous Kc error bar. The product of two successive physical growth factors is the measured quantity; sqrt of it is only a geometric mean, not a claim that the [2,8] steps separately have equal factors.

## Physical central lens

Use exact sine family in canonical (t,P) from 176, independently of standard-map values. Start at previous endpoint k=1.264325419549889518094256248903154 with even full periods72,1292, original windings17,305. Since the orbits are self-antipodal, their quotient periods36,646 carry the correct rotations17/36,305/646. Compute half monodromy H explicitly; quotient residue r=(2+tr H)/4. Use analytic full derivative divided by 4(1-2r) from 176; check antipodal half closure below1e-20. No identification with earlier period-five satellite branch. Inverse domain extended to the natural sine branch (-pi/2,pi/2), a change from 176; physical audit separate. Start from exact 176 seeds, continue by analytic shot predictor in k, step at most .00005, halve on failure, reject changes in root >10|dk| or r >.1, full closure/winding/separation checks from 176. The preliminary wider scan output was overwritten by the final narrower scan; no numerical claim relies on it. The retained scan reaches1.2652 with sign change between1.2651254195 and1.2651754195. Newton correction at the latter, max1e-5, target1e-18, max12, converged in 4 evaluations.

k=1.26517442486694926322371955389522
x72=-.7616472506899862004975780491583757
x1292=-.7616345915990293830909100203237486
r36=.1398222472219378669806338659278904
r646=.1398222472219378669805597262453832
r36,k=27.79723668676561216404538878980926
r646,k=445.0652143339062744044481406780105
ratio=16.01113158653657827481738455251294.
Antipodal deviations3.86e-31 and5.73e-28, full closure7.15e-31 and3.40e-28 in analytic tangent implementation; independent ray audit closure2.94e-30 and2.62e-27. Crossing mismatch7.42e-23. Direct independent central difference of actual quotient residues at k +/-1e-8, re-solving both branches, agrees with analytic slopes to relative6.06e-13 and1.65e-10. Ray audit via independent circle intersection, specular reflection and mirror, using binary128 on all1364 states, min disk margin .4119938762363191, min flight .3268939176372560, max component discrepancy1.1333e-33. No invalid collisions. These are actual physical orbits, not merely formal stationary solutions.

## Interpretation

On the same quotient periods36,646 the two independently computed multipliers16.032135439999499 (standard) and16.011131586536578 (lens) differ by about0.1310%. Relative discrepancy to longer standard result16.0305013 is about0.1208%. Residues .134709 and .139822 are not equal; finite-period corrections remain. This numerical agreement supports the quotient-class interpretation of 176, not a proof of causation or limiting universality. In particular the previous ratio2.0573 arose from the wrong mixed-phase/full-residue comparison, and is not an exponent of the quotient class. No higher-period lens crossing is computed here; do not treat the standard result as an extrapolation of lens. No claim about action scaling, full function convergence or novelty. A finite further test would be independently continue lens full q23184 with quotient period11592, compare same phase646->11592, retaining physical admissibility and antipodal tests. Do not assume root from 176 belongs to that branch.

## Reproduction

Python3.13.5 NumPy2.3.5 SciPy1.17.0 Numba0.65.1 GCC14.2.0 libquadmath. All actual executed source, retained logs and 6 seed vectors in archive described by checkpoints/177/manifest.json, archive and each member byte-identical on rematerialization, all seed arrays parsed and finite. No expensive unresolved numerical caches; roots and seeds sufficient for independent reproduction. Run in extracted archive directory, OPENBLAS_NUM_THREADS=1 python run_standard.py; python seed.py with same setting; compile quad.cpp, lens.cpp, lens_cross.cpp, audit.cpp each with g++ -O2 -lquadmath. Exact commands in manifest. No manuscript changes.
