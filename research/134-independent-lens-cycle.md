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
