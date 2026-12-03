# 134. Independent lens-seeded renormalization cycle

2026-12-03. Continuation of 133. NUMERICAL: wide-domain physical lens pair sampled independently; autonomous two-cycle and penalized Newton experiments. OPEN: resolution-converged common fixed pair. No manuscript changes.

## Initial data and first experiments

At k=1.477985701709734045 (133), use 133 angular chart, roots q72 kind1 and q305 kind2 from 132 polished at new k. Positive ordered angular hulls, q72 A=5.2304005087515555e-7, q305 A=3.2141649116237355e-9, residues +.1627337110643337,-.1849365035277573. Sample q305,q72 in shared chart on Chebyshev-Lobatto square R=.95 n=32, use reversal S(x,z)=S(-z,-x) to compute triangle i+j<=n and reflect its values and endpoint jets. 561 endpoint pairs, 1122 binary128 segment solves (including diagonal of reflection). All succeeded; min disk .112366130, min flight .0883685484, max angular endpoint error 9.51594445e-25, max 7 Newton iterations, positive twist required by evaluator. Same axis balancing as 132; compare derivatives of interpolated functions with exact derivatives at sampled/reflected nodes. Max gradient G,H 5.88408e-10,2.06886e-10; max mixed 1.23480e-9,2.42033e-10; max pure second 4.22030e-7,8.37273e-8. Not a uniform derivative bound. No standard-map function or coefficient enters initialization or optimization.

Initial autonomous two-step residual coefficient norm 1.16976222515, Lambda 94.2088755326; input/intermediate sampled commutation gradient defects 1.30374e-10,2.43107e-6. Ambient derivative eigenvalues 400.7980233,19.21031692,1.36466671,.70426698,... . Direct penalized Newton (130, n32, k40,w10) accepted two damped steps; residual .90804217847 but independent gradient defect .0109921000 and Lambda94.95314284, training set changed, stopped. Rejected as physical candidate.

Instead advance TWO autonomous palindromic steps, no physical solver. Area factors .0177693266922853,.00634081945820843, intermediate extent .78526528492,.58199332135, residual <2e-11. Output q5473-equivalent residue -.181408411153 vs independent 133 -.181271788764. The new seed full cycle residual .0963706119071, Lambda92.3494295276, ambient eigenvalues 390.21139083,18.40912384,1.04225879,.78819923,.04599698,... . Input/intermediate composition defects1.14201e-5,.000463228. From this seed run 130 penalized Newton with k40,w100, five accepted steps:
|step|coefficient residual|max holdout gradient defect|Lambda|
|--:|--:|--:|--:|
|0|.0963706119071|.000463227958|92.3494295276|
|1|.0502080588649|.000368781595|92.2271888880|
|2|.00267583538124|.000167002928|92.0690289631|
|3|.000280112273556|.0000271493598|91.8881781176|
|4|.000133305478203|.00000897743083|91.8405565473|
|5|.0000875094059894|.00000220468868|91.7978027506|
Final residues -.176595425253,+.178890395898. Direct P commutator 5.4507e-7,2.98755e-6 (9/25 valid points). Cycle residual falls substantially but Lambda shifts away from physical reference92.1375, so no accepted converged physical cycle yet. All steps use only lens-polynomial pair; no physical parameters fitted to standard map.

Reproduce in scripts/134: compile sample.cpp g++ -O2 -lquadmath -o sample. Run ./sample 32 .95 0 1 > row0.log; ./sample 32 .95 1 5 > r1.log; ./sample 32 .95 5 10 > r5.log; ./sample 32 .95 10 17 > r10.log; ./sample 32 .95 17 33 > r17.log. OPENBLAS_NUM_THREADS=1 python lens.py 32 row0.log r1.log r5.log r10.log r17.log; python advance.py 32 lens32.npz 2; PYTHONPATH=../126:../129:../125 python ../130/constrained.py 32 lens32.npz 40 10 5 (failed physical refinement); same command with advance32_2.npz 40 100 5. All in /tmp/klin134, binary128 initial, float64 standalone, same libraries as 133/130. Local source hashes sample.cpp ed4cd37903359b7ad858da1894fb08236b056841, lens.py 67fce96f99bce6830e1473f3120339821f93d71d, advance.py b2d69c1ed2f02d0d8371fdbd874e4fc7bab3686d. Repository changes only include/import path adaptation; readback verified. No manuscript change or literature novelty claim.


## Higher resolution independent refinement

Zero-pad the coefficients of the autonomous lens seed advance32_2.npz to degree48 on the same R=.95 square, NOT the standard-map coefficients. Five accepted steps with 130 algorithm, Krylov dimension40 and penalty100. Fixed train39/61 and holdout36/54.
|step|cycle residual|max holdout gradient defect|Lambda|
|--:|--:|--:|--:|
|0|.09557563802230536|.000462712761813533|92.34678316431248|
|1|.005572752190379156|.000350909674345257|92.2227402022751|
|2|6.503278251654442e-6|3.112694144657980e-7|92.17022251679712|
|3|5.018873180079427e-6|2.451462688402017e-7|92.16088012095305|
|4|2.695579194398578e-6|1.447602537840709e-7|92.14973122630164|
|5|1.007207591053034e-6|5.241834899472053e-8|92.1439807253093|

Step3 half step, others full. Then zero-pad this refined LENS n48 solution to n56 and perform three further steps, same settings:
|step|cycle residual|max holdout gradient defect|Lambda|
|--:|--:|--:|--:|
|0|4.257736344113272e-6|4.717543977683647e-8|92.14396594861492|
|1|5.528870886213078e-7|2.813404020862720e-8|92.1400923662326|
|2|3.666884617537161e-7|1.455415121753845e-9|92.14027491892512|
|3|2.858997463243175e-7|1.579720132482976e-9|92.13979133546346|

Last step half step. Higher-resolution residual at start shows collocation error as in 131. Final n56 residues -.18103699445624258,+.17924124131987107, area factors .018521257672633563,.006359677270581093, r=.18952464808444286,.241938600359948, t=.09772479653612866,.026286327444729293. Direct phase-space commutator max P error 1.22326482e-9 and2.76824086e-9 on9 and25 valid points, respectively. Final independent off-grid cycle discrepancies max action G2.49571495e-7,H3.83614361e-7, mixed G1.01864477e-5,H3.05894748e-5, pure second G2.06009310e-5,H6.36852950e-5. Not a global error bound.

## Comparison of independently optimized lens and standard-map pairs

Both use the same normalization, reversal projection, polynomial representation, domain and optimizer (130), but distinct initial physical samples. No standard-map coefficients or reference constants used in the lens optimization. Compare only after optimization. For each phase compare two pairs on identical 19x19 uniform grid [-.9,.9]^2; relative action error is max absolute discrepancy divided by max absolute standard-map action on that grid, per function. At n48 compare 130 constrained48_100.0.npz; at n56 compare 131 constrained56_100.0.npz. Phase1 is the input fixed-cycle candidate, phase2 its one-step output.
|n|phase|relative G|relative H|max mixed G|max mixed H|
|--:|--:|--:|--:|--:|--:|
|48|1|1.18346383e-5|1.44058551e-5|5.30092627e-5|6.84907300e-4|
|48|2|4.11487691e-5|1.04828145e-4|1.39325767e-3|3.26698785e-4|
|56|1|7.68508662e-7|7.22616097e-7|7.80669182e-6|4.11348064e-5|
|56|2|2.99545563e-6|6.58054911e-6|7.87165639e-5|1.94835584e-5|
n56 absolute action differences phase1 G1.61525486e-6,H1.90368177e-5; phase2 G4.56054839e-6,H4.91841469e-5. Max gradient differences phase1 G3.29635239e-6,H2.71566487e-5; phase2 G7.03601807e-6,H4.05647862e-5. Mixed derivative discrepancies also decrease in all four comparisons. Relative H includes its linear term. No continuum norm or uniqueness proof.

Compute unconstrained ambient derivative of two-cycle on both final n56 pairs, as 129 physical.obs; eigenpair residuals <=1.34e-9. 
|mode|lens eigenvalue|standard eigenvalue|lens input RMS commutation tangent|standard input RMS|
|--|--:|--:|--:|--:|
|largest|389.291212346927|389.293841721464|.375418692809|.375418437164|
|physical candidate|18.198934128389|18.199320137632|8.04868661e-8|5.20884436e-8|
|near unit|.999996100388|1.000010129642|.024370609114|.024370800272|
|next|.818543224762|.818535820781|.021268226633|.021268085241|
|small positive candidate|.0464205589814|.0464646052264|3.87260445e-7|1.35331411e-7|
Other computed modes complex .00465005474 ± .00589170499i (lens) and .00440441182 ± .00481331414i (standard). At n48 physical-mode eigenvalue lens18.20753760714 vs standard18.19804755494. At n56 delta candidates sqrt(mu) lens4.266020877632, standard4.266066119698, relative difference .00106051%; geometric factors lens92.13979133546, standard92.14003611440, relative difference .000265660%. This is compelling evidence for a common numerical fixed-cycle candidate of these two physical families, not a theorem. Both are approximate solutions to the SAME discrete equations; agreement may reflect a common basin of the numerical solver and does not independently prove dynamical attraction of all exact critical maps. The finite-parameter choice remains approximate; commutation is sampled, not exact; the near-unit and largest modes still violate sampled tangent constraints. No full restricted spectrum or universality for all billiards. The small positive mode is now close between the two n56 refinements but prior resolution variation (131) prevents a definitive stable eigenvalue claim. No manuscript change.

Reproduction addendum: from scripts/134, using the preceding generated advance32_2.npz, run OPENBLAS_NUM_THREADS=1 python -c "from lens import *;p,sg=resize('advance32_2.npz',48,.95);np.savez('advance48_seed.npz',c=vec(p),sign=sg)". Then PYTHONPATH=../126:../129:../125 OPENBLAS_NUM_THREADS=1 python ../130/constrained.py 48 advance48_seed.npz 40 100 5. Repeat zero-padding from constrained48_100.0.npz to n56 (lens56_seed.npz), then constrained.py 56 lens56_seed.npz 40 100 3. OPENBLAS_NUM_THREADS=1 python compare.py 48 constrained48_100.0.npz /path/to/130/constrained48_100.0.npz, similarly n56 with 131 checkpoint. Standard n56 spectrum independently computed using python -c "from lens import *;p,sg=resize('/path/to/131/constrained56_100.0.npz',56,.95);obs(p,sg,56)". compare.py exact executed blob004812178acd966f01971a4657575af67c3b0f0c. Checkpoints generated locally, not committed; scripts and parameters reproduce them. No interval verification. Next: cross-resolution residual of both n56 solutions at n64+, independent adaptive patches or rigorous operator bounds; investigate stable-mode tangent and extend to other metallic classes and physical billiards. No claim of new literature priority or derivation of Planck's constant.
