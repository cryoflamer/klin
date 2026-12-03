# 138. Autonomous metallic composition for silver and bronze classes

2026-12-03. Continuation of 137 and 94,118–125. PROVEN: reversal-compatible composition identity on exact commuting reversible maps with regular compatible generating branches. NUMERICAL: first autonomous multigeneration calculations for m=2 and m=3. OPEN: converged fixed cycles and eigenvalues for these classes, cross-model tests, analytic dependence on m. No manuscript edits.

The working container was reset since 137; older local checkpoints unavailable in this session. Reopen repository rules and 94/119/123/124/125. New binary128 evaluator sample.cpp implements kind0 stationary half-orbits and two-endpoint stationary action as 119/124, independently reconstructed, not old source verbatim. K2=.957445408, K3=.890863502 from 94; no new critical tuning. Initial continuation from zero in 201 steps; later hull interpolation, residual target2e-32, positive internal pivots and negative mixed derivative at each accepted surface sample. Use shared normalized chart g, A=g²/|b|, common momentum shift and axis gauge. Sample half Lobatto square i+j<=n, reconstruct reversal-related jets. Exact phase0 orbit signs are m2 alternating (-,+) for q29,70,... and m3 (-,-,+) for q33,109,360,...; sign of spatial orientation of first join alternates every generation for BOTH classes.

## Parity-compatible operator

For m=2l use palindromic word A^l B A^l. For m=2l+1 choose word A^l B A^(l+1) in temporal order, and average its reduced action J(X,Z) with J(-Z,-X) before fitting. For exact A,B commuting and individually reversed by I:(X,P)->(-X,P), either word gives B∘A^m and is reversed by I. On a compatible regular symmetric branch its type-I generator is equal to reflected generator up to an additive constant; reflection is involutive so the constant vanishes (or compare actions relative to origin). For approximate independent polynomials, average is a reversible regularization, NOT generally the generating function of the exact original word. Negative mixed derivative must be checked on the resulting branch, and exact commutation is not guaranteed. r=abs(first join), t=r abs(J_XZ), area=rt, P=(J_Z-J_X)/2 at origin, common momentum shift and axis gauge as 123; for odd m the raw chain can have nonzero diagonal force, so r from raw chain is not necessarily an exact fixed-point normalization of the averaged map. Symmetry of averaged action restores the diagonal force at origin, but no exact constrained operator defined yet. Use nearest-neighbor continuation on output Lobatto grid, stationarity tolerance2e-12, positive internal join Hessian and negative input bond twist, max40 Newton steps,24 halvings, no extrapolation. Odd initial join seed sign*(1,-2,-1)/3; even sign*(1,-1)/2. No original-map evaluations during autonomous iterations.

Negative control: m3 n24 R=1.25 with ordinary A^3 B order, seed sign*(1,2,3)/3, otherwise same action projection. q33→109 completed, area relative error -7.6752e-5, extent1.21700746, raw symmetry defect8.71068e-5; second step failed join damping. Improved balanced odd word, smaller domain R=1.05, n32, q33 starting pair: five complete steps to12970, first two scale relative errors -1.46239e-7,+6.71446e-6, exact-pair sampled relative action discrepancies at109 (2.10341e-7,1.84916e-7), at360 (4.63486e-6,5.13441e-6). At final step raw action reversal discrepancy .00361646, diagonal force .000587377, so refine resolution. m2 n24 R=.95 four complete steps to985; first two scale relative errors -5.51896e-5,+.000382658. No fixed-cycle optimization in these runs.

## Higher-resolution autonomous results

m2 n40 R=.95 initial q29/q12, six steps to5741; exact reference surfaces also independently computed for q70,169, not used in iteration. m3 n48 R=1.05 initial q33/q10, six steps to42837, independently compute reference scales only through q12970. Both runs complete; no extrapolation. m2 and m3 tested separately on their own charts; no optimization against 94 action-gap constants.

|m|output q|rt autonomous|relative rt discrepancy to direct orbit|residue discrepancy|
|--:|--:|--:|--:|--:|
|2|70|.130727284764487|-2.41257858e-9|-1.38646946e-7|
|2|169|.034713611567099|1.31410612e-6|2.22858863e-6|
|2|408|.130369894683514|-1.18904420e-5|-9.43872263e-6|
|2|985|.034700830300083|2.89769798e-5|3.11775029e-5|
|2|2378|.130297142217353|-.000205882565|-.000113851982|
|2|5741|.034708830343669|.000328461432|.000274621828|
|3|109|.028921031591336|-2.94788638e-11|1.04526859e-8|
|3|360|.036445520713455|1.41413503e-7|1.48336966e-7|
|3|1189|.014616056546919|1.08379958e-6|2.19440328e-6|
|3|3927|.028947588808681|-1.56144136e-6|2.09037226e-6|
|3|12970|.036452389122763|5.01961072e-5|3.37751970e-5|
|3|42837|.014614567409265|not computed|not computed|

m2 n40 q169 compared to independent direct action pair on 13x13 [-.75,.75]^2: relative G,H discrepancies1.32458e-6,1.30922e-6, mixed5.02265e-6,7.27461e-6. m3 n48 final raw reversal discrepancy8.78329e-5, maximum across run, final diagonal force -1.26217e-6; max chain extent .959517, all within domain. m2 raw reversal discrepancy ~4e-14, max chain extent .85196. These are sampled not certified bounds. Six steps each produce 2*6*(41²+49²)=48984 new nodal action values. Direct-reference samples at higher q are independent of autonomous output. No verified period42837 exact orbit.

## Cycle phase and scale

For odd c compare with simultaneous canonical reflection (X,Z)->(-X,-Z) of the earlier pair since join sign changes. This is a discrete convention, no fitting. Compare cycle c=2 for silver and c=3 for bronze in the common chart. Relative action discrepancies on 13x13 [-.75,.75]^2:
|m|q|c|relative G|relative H|per-generation area compression over cycle|
|--:|--:|--:|--:|--:|--:|
|2|169|2|.00145643|.00647177|14.844548049|
|2|408|2|.00060430|.00024008|14.864881207|
|2|985|2|.00022639|.00073561|14.867618526|
|2|2378|2|.00017008|.00010300|14.871768675|
|2|5741|2|.00023899|.00026872|14.870054678|
|3|1189|3|.00043590|.00334554|40.188699126|
|3|3927|3|.0000674783|.0000308667|40.176405338|
|3|12970|3|.0000361498|.0000448660|40.173881815|
|3|42837|3|.0000843161|.0000849685|40.175246262|

Unreflected three-generation bronze comparison has order-one H discrepancies (n32); reflected cycle comparison much closer. Two-generation bronze comparison at n48 remains large (relative G .35–.60, H .65–.75). Three-generation silver comparison similarly large even after reflection. Thus the observed approximate cycle periods match arithmetic symmetry periods, but no minimality or limit proof. Last n48 bronze three-cycle with direct reference through q12970: Lambda_aut=40.173881815, Lambda_geom=40.174547598 (direct reference scales), 94 action-gap Lambda=40.174721039. Last n40 silver: Lambda_aut=14.870054678, Lambda_geom=14.870965525, 94 action-gap Lambda=14.871340881 (different last endpoints). Agreement between autonomous and direct geometric scale ~.00613% (silver), .00166% (bronze), not a continuum error estimate. m3 final q42837 no direct scale reference. Nonmonotone cycle errors suggest numerical drift, and no fixed-cycle equation solved or eigenvalues computed. Compare m4 137: Lambda approximately92.1394. This establishes a useful extension of the algorithm, not completed universal family.

## Reproduction

Actual /tmp/klin138, GCC14.2.0/libquadmath, NumPy2.3.5 SciPy1.17.0 Numba0.65.1. Source hashes sample.cpp e12e77246749d331d44e974d5c1cb9f9569d34e0, iterate.py fe0172a8077c24b3b45f63d86b97c9bccc143027, reflected.py e3877902600b7922c8dc1da582663ca278ad1c9d verified against executed files. g++ -O2 sample.cpp -lquadmath -o sample. Commands:
- ./sample 2 29 169 24 .95 > m2.log; ./sample 3 33 109 24 1.25 > m3.log
- For ordinary control copy iterate.py to ordinary.py and replace odd sequence [A]*(m//2)+[B]+[A]*(m-m//2) by [A]*m+[B], odd seed by sign*np.arange(1,m+1)/m; executed blob ce533efbbf64feef5e136536de60e7f5eebe24cd.
- OPENBLAS_NUM_THREADS=1 python ordinary.py 3 24 1.25 33 4 m3.log; python iterate.py 2 24 .95 29 4 m2.log
- ./sample 3 33 360 32 1.05 > m3b.log; ./sample 2 29 169 40 .95 > m2b.log; python iterate.py 3 32 1.05 33 5 m3b.log; python iterate.py 2 40 .95 29 6 m2b.log
- ./sample 2 999999 5741 2 .95 > scale2.log; ./sample 3 999999 12970 2 1.05 > scale3.log (orbit scales only).
- ./sample 3 33 33 48 1.05 > m3c.log; python reflected.py 3 48 1.05 33 6 m3c.log scale3.log > iter3c.log; python reflected.py 2 40 .95 29 6 m2b.log scale2.log > iter2c.log.
Use OPENBLAS_NUM_THREADS=1 for all Python runs. Next: generalize analytic derivative of 129 including odd symmetrization, signed cycle reflection, and commutation penalty of 130; solve full two/three-cycle equations and compare their spectra rather than fit m-dependent functions prematurely. No literature priority claim or fundamental Planck-scale inference.
