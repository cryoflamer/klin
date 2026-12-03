# 136. Independent gravitational-wedge renormalization cycle

2026-12-03. Continuation of 135 and 134. PROVEN: local action-coordinate identity below. NUMERICAL: independent physical wedge initialization and approximate cycle, comparison with lens and standard-map pairs. OPEN: continuum convergence, uniqueness, rigorous spectrum and universality. No manuscript changes.

## Canonical chart and choice of phase

Use 135 reduced alternating-wall map, k=1.1813748223512412 and L(t,z)=(t+z)^2/4+(t+z)^3/24-k(t²/2+t³/6). In coordinates t=sqrt(1+2P)-1+Y, v=P-k(t+t²/2)/2, the reversor I1 acts (t,v)->(t,-v). Define a=-c t,b=-v/c, x=atan2(b,a)/(2π), y=+π(a²+b²), c=|M21/M12|^(1/4)=.7012182398768023399534232965029486 from the linear map in (t,v). Here dx wedge dy=-dt wedge dP: the sign of the original canonical form is reversed to give positive return twist at the selected anchors. The exact identity is P dt=-y dx+dχ, χ=t v/2+k(t²/4+t³/12). Hence the new action W=-sum L+χ_final-χ_initial, with W_x=-y_initial,W_z=y_final, is appropriate to the new sign convention. This changes no absolute action gap or residue. Chart excludes center, uses angular lift, local only. The initial trial on I2 positive-P axis gave b_J negative before action-sign reversal; after sign reversal q72 g=.0148556861,b_J=6.1923875, q305 g=.0037673521,b_J=61.1395948, raw short-return mixed derivative at center -9.87335 and strong coordinate curvature. Chose I1 negative-t ray for the independent test, not by fitting a previous universal function. q305 positive residue at I2 negative P advanced by152 reduced steps to I1 negative t; q72 negative residue kind1 advanced by36; q1292 negative residue kind1 advanced by646. q305 corresponds to positive-residue phase, unlike previous lens/standard q305.

|q|angular hull g|min ordered gap|b_J|A=g²/b_J|R|
|--:|--:|--:|--:|--:|--:|
|72|.00355306680008|.00243303366295|.484582888491|2.60518561131e-5|-.19449300598|
|305|.000612680601132|.00039194687221|.902854453600|4.15767477811e-7|+.17658012337|
|1292|.000146225280553|.0000693707892491|8.17468298219|2.61561613086e-9|-.18161546892|

Physical trajectory and endpoint shooting as 133, with new chart/action. Full 305/72 shared normalized pair on Chebyshev-Lobatto square R=.95, symmetry half-grid i+j<=n. Use same y_ref, A and common axis gauge. Positive b_J at accepted endpoints; physical margin checks along all trajectories, exact winding, ordered anchor hull. n24:325 pairs,650 solves, max long mixed derivative interpolation discrepancy .00732206; n32:561 pairs,1122 solves, max long gradient2.05045e-5, mixed .00138987, pure second .01468395. n48:1225 pairs,2450 solves, no failures, min height .12081938, min flight .07756344, max endpoint angular error9.7363e-25, max9 Newton iterations. At sampled/reflected nodes max gradient G3.04898e-7,H1.17311e-11; max mixed G2.41514e-5,H2.78956e-10; max pure second G4.91643e-4,H2.67027e-9. These are interpolation errors on nodes, not uniform bounds; reversal imposed using exact relation, no independent computation of reflected half. Coarse n2 q1292 grid also passed 12 segment solves but not used in optimization. No original-map evaluation after initial q305/72 sampling.

## Autonomous initialization and Newton refinement

n32 first two autonomous scales .006290084201526166,.018407406795045697; output residues -.181899422707,+.179309859922. n48 first three autonomous scales .006291046172721303,.01839390969878613,.006359099830467537, extents .5788490463,.7897901942,.5830602261, residues -.181614679583,+.179023440678,-.180694038112. For the first two steps geometric factor92.9611609. First step reference independent q1292 residue -.181615468922. Third-step residue compared to independent 135 q23184 -.180855280845. Signs alternate, initial seed sign +1. First step tested both seed signs at n24; both found same palindrome chain (positive first join), not proof of unique branch. Trial Newton from first autonomous step, n48, k40,w100, two accepted factor1/8 steps: residual .1950970 -> .1716894 -> .1509861, holdout defect 2.2638e-6 ->7.8805e-5 ->1.28385e-4; interrupted by execution time limit during next step. Discarded this candidate. Instead use third autonomous output, sign -1. No standard/lens coefficients, fitted targets or reference constants in optimization.

130 algorithm, k40 Krylov dimension, penalty100, fixed training39/61 and holdout36/54, all accepted full steps in final series:
|n|step|coefficient residual|max holdout gradient defect|Lambda|
|--:|--:|--:|--:|--:|
|48|0|.06973163351147743|.0003771064709712224|92.03080586885002|
|48|1|.0006114661518137677|2.3912344979670763e-6|92.1454988508034|
|48|2|3.4864736427404873e-5|1.145892922771452e-7|92.15605141057655|
|48|3|4.647734766834103e-6|1.4186145169681197e-7|92.15467730055472|
|56|0|2.785121133438102e-6|1.36677698492349e-7|92.1546622639486|
|56|1|1.3746263834835e-6|1.5079902437875603e-7|92.1487084020511|
|56|2|8.46380449986441e-7|3.206333332173017e-8|92.14342684951765|
|56|3|2.807176290690407e-7|4.176317069948254e-9|92.14178311768426|
|56|4|1.8547610723515588e-7|2.2806612154369077e-9|92.1409084400981|
|56|5|1.8195188117692894e-7|1.1299283730892284e-9|92.14065104065479|

n56 initialized by zero padding wedge n48 refined solution. Final residues -.18104445690980622,+.17924303540421485. Independent 17x17 grid [-.9,.9]^2 max cycle action discrepancy G2.54188e-7,H1.98951e-7, gradient1.88517e-6,1.88428e-6, mixed7.06530e-6,1.14424e-5, pure second2.50776e-5,3.73283e-5. Direct phase-space commutator P max1.81169e-9 and2.77543e-9 on9/25 valid points. No global constraint proof.

## Independent model comparison

Negative-residue phase of wedge has short-return gradient sign opposite to the earlier standard/lens phase; simultaneously reflect X,Z -> -X,-Z (canonical reflection of both phase coordinates) and change chain seed sign from -1 to+1. No continuous coordinate fit. Reflection multiplies each Chebyshev coefficient c_ij by (-1)^(i+j). Recompute cycle after reflection; roundoff gives residual1.82041909e-7, area factors .018521257174511398,.006359558766528295, r=.18952255975439516,.24193779712047306, t=.09772587072754475,.026285924903918793, Lambda92.14065103719574. The matching reflection is chosen by the discrete sign convention, not by minimizing differences.

Compare wedge n56 with independently refined standard n56 (131) and lens n56 (134) on 19x19 uniform grid [-.9,.9]^2, both phases. Relative action discrepancy max absolute difference divided by max absolute reference function on grid, per function. 
|reference|phase|relative G|relative H|max mixed G|max mixed H|
|--|--:|--:|--:|--:|--:|
|standard|1|3.56824278e-6|1.03422049e-5|1.83090066e-5|1.78886144e-4|
|standard|2|4.16369811e-6|1.08311631e-5|1.32717227e-4|2.79295632e-5|
|lens|1|3.21989105e-6|9.61958186e-6|2.37889092e-5|2.20020950e-4|
|lens|2|7.15916338e-6|1.74115977e-5|2.11433791e-4|4.62699122e-5|

Absolute action errors vs standard G,H phase1 7.49974824e-6,2.72458183e-4; phase2 6.33918477e-6,8.09539614e-5. Vs lens phase1 6.76758342e-6,2.53421365e-4; phase2 1.08997332e-5,1.30138108e-4. H relative metric includes linear term. These comparisons are sampled and do not establish uniform convergence.

Ambient analytic derivative of two-cycle at reflected wedge candidate, Arnoldi residual <=8e-10:
|mode|wedge eigenvalue (first run)|input commutation tangent RMS|
|--|--:|--:|
|largest|389.2971695941|.3754187487|
|physical candidate|18.2008088819|8.0531282e-8|
|near unit|1.0000108145|.0243709076|
|next|.8185421593|.0212684651|
|small positive candidate|.04658656207|5.25351049e-7|
Other pair .00338061723±.00556387941i. Repeat spectrum in lens comparison: large389.2971695940, physical18.2008087530, near-unit1.0000108089, next.8185421507, small positive .04626939884, complex .00534919926±.00769467158i. Small modes vary appreciably between Arnoldi runs despite small algebraic residuals (nonnormality or numerical sensitivity; cause not isolated). Do not claim converged stable spectrum. Physical candidate sqrt(mu)=4.266240602904. Compare standard Lambda92.14003611440, delta4.266066119698; lens Lambda92.13979133546, delta4.266020877632. Wedge relative discrepancies .00066738%,.00409003% vs standard, .00093304%,.00515059% vs lens. Largest mode strongly violates sampled commutation; physical candidate nearly tangent. Not a proof of physical restricted spectrum or continuum convergence.

This is evidence for a common approximate numerical two-cycle found from three distinct physical maps, but same discretized operator and optimizer, so common numerical basin does not establish dynamical attraction, uniqueness or exact universality. Critical k finite-period only. No independent n64+ validation in this experiment. Further work: cross-resolution all three pairs, test physical constrained spectrum, quantify chart dependence, rigorous bounds before asserting universal fixed object.

## Reproduction

Actual /tmp/klin136, GCC14.2.0/libquadmath, NumPy/SciPy/Numba as 135. Build sample.cpp via g++ -O2 sample.cpp -lquadmath -o sample; ./sample 24 .95 0 25 305 > w24.log; ./sample 32 .95 0 33 305 > w32.log; ./sample 48 .95 0 49 305 > w48.log; ./sample 2 .95 0 3 1292 > test1292.log. sample.cpp hash584d1fa18aa61eda404c1f2d4f04262938ac2301 after include adaptation; loader.py a33f1d7553d803d5bd4d54b0728ec4436e21fa77 after relative path adaptation; compare.py fe0726108544b8975450d77516c6d00d3139c38c exact executed file. Hashes verified against local sources. advance.py is a reconstructed equivalent wrapper (not the exact executed commands; actual commands below), blobce5f32d1dbc62e255985ed50be907140d37b3fa7. Set OPENBLAS_NUM_THREADS=1 and PYTHONPATH=../126:../129:../125 where needed. In Python from loader import *; p=read(48,.95,['w48.log']); np.savez('wedge48.npz',c=vec(p),sign=1); s=Step(p,1,48); t=Step(s.out,-1,48); np.savez('advance48_1.npz',c=vec(s.out),sign=-1); np.savez('advance48_2.npz',c=vec(t.out),sign=1); u=Step(t.out,1,48); np.savez('advance48_3.npz',c=vec(u.out),sign=-1). Same initial two steps n32 for control. Run python ../130/constrained.py 48 advance48_3.npz 40 100 3. In Python p,sg=resize('constrained48_100.0.npz',56,.95); np.savez('seed56.npz',c=vec(p),sign=sg). Run python ../130/constrained.py 56 seed56.npz 40 100 3; copy constrained56_100.0.npz to first56.npz; python ../130/constrained.py 56 first56.npz 40 100 2. Compare: python compare.py 56 constrained56_100.0.npz /path/to/131/constrained56_100.0.npz, same with 134 lens checkpoint. Initial direct trial used advance48_1.npz (not accepted). No manuscript changes, no interval certification or novelty claim.
