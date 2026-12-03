# 128. Physical parameter tangent and autonomous sensitivity

2026-12-03. Continuation of 126; deferred quantum tasks separately in 127. PROVEN: differentiation of the stationary reflection branch and monodromy, under nonsingular internal Hessian. NUMERICAL: exact binary128 parameter tangent and five standalone float64 iterations at K0 and K0±1e-6; degree40 and compensation controls. OPEN: fixed pair/cycle and full operator spectrum. No manuscript changes.

## Exact tangent

Use standard map of 119 and kind0 reflection orbit at stored K0=.804725446277794, m=4. For half-orbit displacement u, residual g(u,K)=D u-K sin(2π(x+u))/(2π)=0, including reflection endpoint conditions in D. Differentiate: (D-diag(K cos(2π(x+u)))) u_K = sin(2π(x+u))/(2π). Reuse tridiagonal Thomas solve. Extend u_K by same odd reflection as u. At full orbit node x_i, set v_i=K cos(2πx_i), v_i,K=cos(2πx_i)-2π K sin(2πx_i) u_i,K. M_i=[[1+v_i,1],[v_i,1]], M_i,K=v_i,K [[1,0],[1,0]]. Accumulate J and J_K by product rule. R_K=-tr(J_K)/4. For g the positive hull neighbor gap, b=J12 and A=g²/|b|, differentiate log A: 2g_K/g-b_K/b. Thus derivative of log area ratio from old to new is (log A_new)_K-(log A_old)_K. The reflection orbit is independently polished at K0±1e-9 for central differences. Seven periods q=4,17,72,305,1292,5473,23184, binary128, inherited seed4_23184_0.txt. Maximum relative derivative discrepancies 1.511e-10 for R and 3.102e-10 for log A (finite difference error, not certified bound). No new critical K.

## Autonomous parameter sensitivity

Resample initial q17,q4 pair only at K0±1e-6 on degree32 Lobatto grid R=.95; also reuse K0 initial samples from 125. Use 125 palindromic reversal-preserving standalone step, no commutation correction in any run. Each series completes five full-square steps, no original map used after initial samples. Compute residue of longer output polynomial at origin using R=(G_XX+2G_XZ+G_ZZ)/(4G_XZ), valid at its reflection fixed point, rather than only scale determinant. Centered finite difference of entire autonomous process includes changing normalization. Compare to exact tangent:

|q|R_K exact|R_K autonomous|relative discrepancy (signed)|d log(area ratio)/dK exact|autonomous|relative discrepancy|
|--:|--:|--:|--:|--:|--:|--:|
|72|16.3088422747|16.3111003415|.0001384566|18.9814198596|18.9814254864|2.9644e-7|
|305|-70.9048659533|-70.9990673743|.0013285607|-59.2115952714|-59.2565063620|.0007584847|
|1292|296.871007924|296.927535913|.0001904126|346.022400182|346.162045916|.0004035743|
|5473|-1289.98937144|-1295.28432260|.0041046471|-1078.01946942|-1079.52965825|.0014008920|
|23184|5401.71119039|5369.95969566|-.0058780438|6296.58243978|5959.74426934|-.0534953959|

Full two-generation sensitivity ratios sqrt(|R_K(j+2)/R_K(j)|), for q72→1292,305→5473,1292→23184: exact 4.26650567,4.26535366,4.26561629; autonomous 4.26661649,4.27126220,4.25265622. Reference 108 has delta_R≈4.26556. This checks physical tangent propagation by autonomous algorithm, not an eigenvalue of a computed fixed pair. Finite difference step 1e-6 in autonomous runs is larger than exact control, so discrepancies include nonlinear sensitivity and interpolation effects; no extrapolation to zero perturbation tested.

## Can one compensate a single physical perturbation?

Uncorrected degree32 baseline errors relative to exact K0 at each output. Define effective DeltaK_R=(R_poly-R_exact)/R_K, DeltaK_A=log(area_poly/area_exact)/d_K log(area ratio). They are first-order diagnostic equivalents, not fitted physical parameters.

|q|DeltaK_R|DeltaK_A|
|--:|--:|--:|
|72|1.88938045e-7|-6.76005585e-11|
|305|1.46856878e-6|9.74289716e-7|
|1292|1.23981162e-7|5.18613598e-7|
|5473|1.59259941e-6|1.43229430e-6|
|23184|-6.77774346e-6|-7.04687721e-6|

At final step the two diagnostics nearly agree (within ~4%), unlike earlier generations. This is consistent with a substantial physical-tangent component of the final error but does not prove dominance in function space or a single fixed initial perturbation; effective shifts vary and change sign. Test a single compensating +6.8e-6 in initial K chosen from final residue discrepancy, not from area. It reduces final scale and residue discrepancy relative to K0 but worsens earlier levels; not an independent criticality prediction. Compare also degree40 on same square and unshifted K0 (no correction), five steps. All runs completed. Relative scale errors (signed) and absolute residue errors (signed):

|q|n32 area|n40 area|n32 compensated area|n32 Rerr|n40 Rerr|compensated Rerr|
|--:|--:|--:|--:|--:|--:|--:|
|72|-1.28315458e-9|3.44142492e-11|.000129128386|3.08136077e-6|2.51359242e-7|.000114030897|
|305|-5.76875844e-5|-8.10882386e-6|-.000460712653|-.000104128673|-1.77583767e-5|-.000587569383|
|1292|.000179468024|.000263706902|.00255266964|3.68064127e-5|.000191305164|.00206733714|
|5473|-.00154284973|-.000786350405|-.00890715433|-.00205443632|-.00106084472|-.01108080737|
|23184|-.04340123931|-.000694006893|.00175031621|-.03661141268|-.000374124045|.00398036119|

Degree40 final area error ~.0694%, versus 4.34% at degree32; no uniform monotonic improvement (q1292 worsens). Compensation improves last level but fails as a single global correction. Do not label the fitted shifted K as a critical parameter. Physical tangent is captured even when baseline errors are sizeable; no spectrum or limit proved.

## Reproduction

Actual /tmp/klin128, GCC14.2.0/libquadmath; NumPy2.3.5 SciPy1.17.0 Numba0.65.1 as 125. Source hashes match executed files: tangent.cpp 8cc8e0f4d8d78fc8f2449893b284f3dd49b8629d, samplek.cpp 83515e1204039186447bb1a504355105c453ceac, compare.py 2632776183506cb9fc73a86dab0c64d8f6405948. Compile both C++ scripts with g++ -O2 file.cpp -lquadmath -o executable, from 128 directory. Run tangent 4 23184 from directory containing 119 seed (generate as 119). samplek is 124 sampler accepting optional K: ./samplek 4 17 32 .95 .804726446277794 > plus.log; same with .804724446277794 > minus.log; ./samplek 4 17 40 .95 > d40.log; ./samplek 4 17 32 .95 .804732246277794 > tuned.log. Reuse unshifted degree32 s32.log from 125. Run OPENBLAS_NUM_THREADS=1 python compare.py n .95 input.log base for each. Parse SCALE area field and RESIDUE rows; exact tangent columns m,gen,q,R,g,A,R_K,log(g)_K,log(b)_K,log(A)_K,fdR,fdA,relative FD discrepancies. All five runs completed five full square steps (degree32 baseline, plus, minus, compensated; degree40 baseline), 4*5*2*1089+5*2*1681=60370 new action values, not counting initial sampling and exact references. No interval certification, no new literature novelty claim. Next: use stable high-order/derivative-informed representation and test full-cycle functional residual in shared chart; physical parameter tangent is now a measurable diagnostic, not a substitute for spectrum.


## Degree48 control

Same K0, square R=.95, no commutation correction or K compensation; n48 (2401 nodes per action), five complete autonomous iterations. Relative area errors and signed absolute residue errors:
|q|area relative error|residue error|
|--:|--:|--:|
|72|-1.03377306715e-11|2.14280097832e-8|
|305|-3.70408716255e-7|1.25802800538e-7|
|1292|-1.13136429976e-5|-8.02569840627e-6|
|5473|3.25355218949e-5|3.01871483698e-5|
|23184|-8.74987249623e-5|-7.5410375793e-5|

Last scale predicted .01851961168065698, last residue .17916380225250605. At fixed K0 the final area error falls from 4.3401% (n32) to .0694007% (n40) to .00874987% (n48). All n48 sampled error magnitudes improve over n40. This supports numerical convergence over the five tested iterations, not an infinite-generation limit. Reproduce ./samplek 4 17 48 .95 > d48.log; OPENBLAS_NUM_THREADS=1 python compare.py 48 .95 d48.log base. Additional 24010 action values in the five iterations (total 84380 across the six series). No eigenproblem solved.
