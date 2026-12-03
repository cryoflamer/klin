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


## Independent silver degree64 audit

Same spectral.py with m2,n64, own n56 refined pair, no reoptimization. Cycle residual4.94124209568046e-6, Lambda14.870697956241564. Independent phase counts76/119, maxima3.4439596507951364e-8,5.245004541798437e-8. Max G,H cycle action errors5.49555694e-6,8.23984317e-6; mixed1.21798897e-4,1.87543230e-4; pure second2.50704346e-4,4.02592070e-4. Ambient eigenvalues33.12437717465905,5.953430883326008,1.0000315998425056,.7430969210982628,.16328167924169804; input/second-phase direct tangent RMS respectively (1.23792428,6.01798415),(1.51960802e-5,5.44025389e-5),(.52390836,.56326805),(.52884056,.43589552),(3.35925233e-5,2.54234483e-5). Max algebraic residual6.82e-11. Candidate delta2=sqrt(mu)=2.4399653446977494, vs 94 finite estimate2.4415071513. Bronze delta3=cuberoot(37.40215645589205)=3.3442511174546037. Different approximation accuracy; no proof of limit. Reproduce from /tmp/klin140: OPENBLAS_NUM_THREADS=1 PYTHONPATH=/tmp/klin139:/tmp/klin138 python spectral.py 2 64 silver/phase2_56_100.0.npz > silver64.log.

## Independent physical lens initialization

Reuse 92 and 93 finite critical reference parameters, k2=1.499268, k3=1.48815722; no additional critical tuning. Use the canonical chart and action from 132, parent F^5 solved in binary128 by damped scalar orbit shooting for periodic branches and 2D Newton for the parent. Chart constants t_c,c for silver (1.49038267541209057,.22941217950309651), bronze (1.46008806101823493,.47168327487086279); parent closure <6e-34. Select anchor among 5q states by closest angular coordinate to zero with |t-t_c|<.1, require angular distance <1e-20, correct positive winding, ordered hull, b_J>0, full angular closure <1e-22 and all geometric first-hit inequalities (as 132). Rejected four exploratory alternative seeds because anchor/order/twist acceptance failed; do not infer that their physical orbits are invalid. Accepted roots:
|m|q|p|kind|polished root|R|g|A|
|--:|--:|--:|--:|--:|--:|--:|--:|
|2|29|12|2|-.9067954946528054715924376307284993|-.2819740596577055|.03410141350652404|2.71477795093747e-7|
|2|70|29|1|1.513739163259488197452740652444572|.2106136186163828|.01357611493954097|3.19560559519537e-8|
|3|33|10|2|-.8882453717693858014964307436753641|-.1610400654753689|.06478204580686555|7.63384269000330e-7|
|3|109|33|2|-.8986064426348732475360109487639478|-.2197108188181812|.02258707527977851|2.97485570701582e-8|

Angular closure <1e-29 for four accepted anchors, winding correct, sampled physical margins positive. For silver q70/q29, n24,R=.95 triangular Lobatto grid, 325 endpoint pairs,650 segment solves; all accepted with absolute angular endpoint residual <1e-24 and positive b_J. Min other-disk margin .07833166, min flight .06180556. For bronze q109/q33 n24,R=1.05, only116 of325 pairs (232 segments) completed before command timeout; no failures among completed pairs, min disk .08989692, min flight .07049432. Bronze grid not usable as full polynomial. No independently repeated ray trace beyond geometric inequalities here (92/93 contain earlier ray audits).

Silver interpolation using 138 loader, output last two diagnostics are disk/flight rather than pivot/residual as in 138. Reflection restores other half, not independent samples. Max interpolation discrepancies long G gradient2.90979466e-5, mixed7.82940661e-4, pure second .0117049815; short H gradient4.11310084e-6, mixed1.10253584e-10, pure second5.12229879e-4. Initial approximation still coarse. Four autonomous steps with 138/iterate.py, only independent lens pair coefficients, no direct map or standard-map data used:
|step|equivalent q|area factor|R|cycle geometric compression|
|--:|--:|--:|--:|--:|
|1|169|.03408334957305755|-.23820080355810722|—|
|2|408|.12703434107993647|.22660957405546828|15.197365060828265|
|3|985|.03434036706327201|-.23668301252252438|—|
|4|2378|.13046616387529236|.22586440022194434|14.939930839616343|
Max chain extent .851009, max internal stationarity residual2e-12. Compare current standard candidate14.870697917906101: relative difference decreases from2.1967% to.4656%. This is not a fixed-cycle solution or function-level equality, and the physical reference parameter is only finite crossing estimate. No higher-degree lens optimization or wedge test in this study.

Reproduction: /tmp/klin140, GCC with libquadmath, Python3.13.5 NumPy2.3.5 SciPy1.17.0 Numba0.65.1. Actual scripts lens.cpp blob4af91e256b61f9ce131a421099da67a8feed9ff2, lens_iter.py cd92f78084a9b0c93a15e9295c5c3fc8138a3642, spectral.py 762d4a3309a0c42e6e7026c29334e2f0fe53e2cb verified by git hash-object and repository readback. Build g++ -O2 lens.cpp -lquadmath -o lens. Run ./lens 2 24 .95 70 29 1 1.51373916325948819745 29 12 2 -.90679549465280547159 > lens2.log; ./lens 3 24 1.05 109 33 2 -.89860644263487324754 33 10 2 -.88824537176938580150 > lens3.log (second interrupted). OPENBLAS_NUM_THREADS=1 PYTHONPATH=/tmp/klin138 python lens_iter.py 2 24 .95 70 lens2.log > lens2_iter.log. In a repo checkout use PYTHONPATH=../138:../139 (absolute paths if running elsewhere). Next finish bronze grid in smaller batches, improve initial silver resolution and reference k, optimize each independently and compare actual functions and spectra. No novelty claim or manuscript edits.
