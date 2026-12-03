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


## Higher degree refinement and domain control

Use 130 constrained.py with degree56 zero-padded seed, Krylov dimension36, penalty100, two accepted full steps. Same fixed training counts39/61, holdout36/54.
|step|coefficient residual|max training gradient defect|max holdout gradient defect|Lambda|
|--:|--:|--:|--:|--:|
|0|4.4940740268e-6|7.42246109e-9|6.27733687e-9|92.1397046525|
|1|5.1679319174e-7|2.087022999e-9|1.297713159e-9|92.1413167470|
|2|4.0271642407e-7|1.328430255e-9|1.514035786e-9|92.1400361144|

Final residues -.181040431104,+.179241285744. Direct phase-space P discrepancy 1.46156554e-9 and2.97723568e-9 on9/25 valid points. On 17x17 grid max G,H action error 4.11983e-7,5.78581e-7; max mixed 5.96163e-6,2.15659e-5; pure second 2.42746e-5,5.22385e-5. Not a monotone decrease of coefficient residual across independently optimized degrees. No spectrum recomputed at this refined n56 pair. Reproduce python ../130/constrained.py 56 padded56_0.95.npz 36 100 2.

Restrict ORIGINAL n48 candidate to square R=.85 by interpolation at n56 (no optimization), repeat resolution.py. Coefficient residual4.3753480493e-6, Lambda92.13970286796, eigenvalue18.19834829011, large mode389.292293489, small positive .04682935060, near-unit1.00003510. Input commutation tangent RMS of 18.1983 mode2.96545e-8; largest mode .4524812 (different domain/normalization). 25/43 admissible constraint endpoints. Max extent .768815,.563323; sampled action discrepancies G6.93781e-7,H8.04723e-6 on 19x19 scaled grid. Reproduce resolution.py with n56 .85. Stable leading physical candidate under this modest restriction, not proof of invariant domain. Small eigenvalue remains unresolved.

## Independent model comparison: logarithmic kink map

Use 110 model at fixed h=.8694220281, m=4, rho=1/M. Independently refine finite residue crossing using 110 precise.cpp: ./precise 4 .8694220281 72 305 305 1292 .773239. Obtained L=.7732330613760146336175, positive residues .1791622329584418961642,.1791622329584418967043, mismatch5.40e-19, delta_R=4.26552162411013, action gap ratio92.13845979396936, maximum orbit residual2.56e-34, min hull gap .00014558255549. Finite-pair crossing, not certified critical L. Standard map comparison at stored K=.804725446277794 (119), no fitting to normalized functions or root. The logarithmic family is a natural deformation of the standard map, NOT a physical billiard test.

Half-turn x=t-.5 and remove integer m in 110. Use exact positive-twist generating action T(d)+U(x), d=z-x, T(d)=exp[h(rho-d)]/h², U=L(1-cos(2πx))/(4π²). Then y=-exp[h(rho-d)]/h after kick; x increments rho-ln(-hy)/h, y'=y+U'(x); matches 110 after momentum rescaling -P/h and angle shift. Let w_i=exp[h(rho-d_i)]. Interior stationarity (w_i-w_(i-1))/h+U'(x_i)=0, Hessian diagonal w_i+w_(i-1)+U'', offdiagonal -w_i. Thus use 110 Orbit with NEGATIVE L for x=0 reflection seed. Full monodromy from [[1+U''/w,1/w],[U'',1]], same normalization as 119 with g positive hull neighbor and A=g²/|J12|. For both returns in same chart subtract anchor constant, same y_ref*(b-a), add [U(b)-U(a)]/2, divide by A. Endpoint derivatives by envelope and variable-coefficient Schur complement. Independent binary128 Newton (80 iterations, residual2e-30, halvings down to1e-8), initial displacement from respective rational orbit plus linear endpoint interpolation. No use of standard-map trajectories or coefficients in this solve.

All 648 log segments completed (4 generations q17,72,305,1292, two returns each, 9x9 uniform grid [-.75,.75]^2); min internal LDL pivot .5555450534, max residual1.946212394e-30, max normalized mixed derivative -.4537876253. Standard map same 648 samples via 122 pair.cpp. Compare actions, gradient, Hessian using same common axis gauge from longer action in each generation, no matching fit. Relative action discrepancies max|log-standard|/max|standard| separately for each function on grid.
|q|relative G|relative H|max G mixed difference|max H mixed difference|
|--:|--:|--:|--:|--:|
|17|.01406071|.02722247|.07444556|.33793698|
|72|.00102496|.00495934|.02579743|.02077989|
|305|.00070737|.00178186|.00373922|.02507906|
|1292|.00013676|.00037953|.00156418|.00128872|

Compare full cycles 17→305 and72→1292 (same phase). Relative action discrepancies decrease for both functions in both subsequences, and mixed differences decrease too. At q1292 max absolute G,H action differences from degree56 refined standard-map intermediate candidate are .00014291,.00203316 for log model, .00000411907,.0000923038 for standard. Max mixed differences .0015353,.0011759 for log, .0000288823,.000112823 for standard. No independent optimization of a log-model cycle, no proof both families converge to same exact pair, no physical wedge/lens test yet. Relative H includes large linear term; mixed derivative is separate gauge-invariant control. The parameter crossing for log and stored K for standard are not matched to identical finite-generation distances to criticality. These are meaningful function-level convergence indications, not a universality theorem.

Reproduce: local /tmp/klin131, binary128 GCC14.2.0, float64 NumPy/SciPy/Numba as 130. Source logpair.cpp blob1ced9ae5c10dd18263da04cff41982433a682d80 (only include path changed from local ../klin110/precise.cpp to repo ../110/precise.cpp), compare_models.py blob4cd6b487eeb557868c627180069dbab05cd930a0, resolution.py blobe9afd7ffe92479a97a85d1b185522b534aa13778. Build g++ -O2 logpair.cpp -lquadmath -o logpair; ./logpair 1292 8 .75 .7732330613760146336175 > logpair.log; from 122 build pair.cpp and run pair 4 1292 8 .75 > standard.log in 131 working dir. OPENBLAS_NUM_THREADS=1 PYTHONPATH=../126 python compare_models.py constrained56_100.0.npz. Both source samplers include previous repository scripts, no new original-map implementation required beyond stated changes. Next: independent higher-generation log seed and full-cycle optimization, physically admissible lens/wedge branch comparison, then spectrum and continuum certification. No new literature priority claim or Planck-scale inference.
