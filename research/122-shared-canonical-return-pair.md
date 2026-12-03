# 122. Shared canonical return pair and direct composition check

2026-12-03. Continuation of 121. PROVEN: shared canonical gauge for both consecutive returns, exact coordinate transition between such charts, composition identity on compatible branches. NUMERICAL: 26 complete paired grids, 1300 stationary segments, nine full symmetry-cycle comparisons, 53 successful composition checks out of 54. OPEN: convergence of the pair on a composition-compatible domain, critical RG fixed pair/cycle, relevant eigenvalues, physical billiards. No manuscript changes.

## Shared chart

R_j=T^{-p_j}F^{q_j}. On kind0 reflection orbit of generation j set g=g_j, A=mathcal A_j, s=A/g, y_j=p_j/q_j+u_1. For BOTH R_j and R_(j-1) use endpoints a=gX,b=gZ and divide actions by A. Subtract each action's own anchor value (only a constant), subtract SAME momentum term y_j(b-a), add SAME symmetric potential gauge [U(b)-U(a)]/2. For the shorter return, its own fixed point momentum differs from y_j; that difference MUST NOT be subtracted independently. In code, after removing the common integrable kinetic displacement, shift=p/q-y_j for the return being evaluated. Gradient and Hessian otherwise as 121. Let f_j(X)=[G_j(X,0)-G_j(0,X)]/2 for the longer normalized action. Apply -f_j(X)+f_j(Z) to BOTH actions, with no separate gauge for the shorter map. This is one canonical momentum change; both maps commute on compatible domains since both are powers of F with integer translations. Constants per action affect absolute composed action, not maps.

The chart from normalized variables to physical coordinates is D_j(X,P)=(g_j X,y_j+s_j[P-f'_j(X)]-U'(g_j X)/2). The symmetric gauge signs follow from P=-G_X, P'=G_Z. Let r=g_(j+1)/g_j, t=s_(j+1)/s_j. The exact coordinate transition D_j^{-1}D_(j+1) is (X',P')→(r X', t P'+(y_(j+1)-y_j)/s_j+f'_j(rX')-t f'_(j+1)(X')). Its determinant rt=A_(j+1)/A_j; conjugation of canonical maps by this constant-area-scale transformation is canonical. Signed orientation may instead be built into both g and s; in numerical comparison use reversal of both endpoint coordinates for odd cycle length. The operator on this pair is composition (B∘A^m,A) followed by conjugation with the transition. This is an exact finite-generation identity, not a closed normalization functional on arbitrary trial pairs: the chart data here use actual rational orbits. No eigenvalues obtained.

## Numerical pair comparison

Use binary128 continuation of 119, stored decimal K references. For each generation j≥2 solve both endpoint boundary problems independently with common scale (linear response seed, damped Newton, residual <2e-32, max80, max30 halvings), as in 121. Grid 5x5 on [-.125,.125]^2 for both actions and all m. 26 complete pairs (52 surfaces), 1300 segment samples; largest completed q: 5473,3640,8658,18200,4289,6805,10301 for m4…10. Max residual 1.8127815601544857e-32, min internal LDL pivot .5186900411405, max normalized inverse-Hessian symmetry discrepancy 6.438386274464368e-31, max Newton iterations20, mixed derivatives range [-141.8650660270579,-.8545959141676429]. Thus regularity at sampled points, not on whole square. Compare oriented old vs new after c=2 for even m or c=3 for odd m. Max action difference divided by max absolute new action separately for each map (not common denominator for relative error); also max absolute mixed derivative difference. Latest available full-cycle comparisons:

|m|q old|q new|relative G|relative H|mixed G error|mixed H error|
|--:|--:|--:|--:|--:|--:|--:|
|4|305|5473|.0000115175762825|.00036200326698|.0000104749396805|.00431515003695|
|5|26|3640|.00072899489084|.00743270972652|.00144087846914|.01703474449807|
|6|228|8658|.00006838374221|.00093900844205|.00013325912091|.00279796274084|
|7|50|18200|.00038364493758|.00595228080996|.00098279747336|.01415981998586|
|8|65|4289|.00011697644137|.01218330002859|.00078836514515|.81077363189773|
|9|not completed|not completed|—|—|—|—|
|10|101|10301|.00009155077650|.01074934232249|.00053180155557|1.67910075835701|

Nine total full-cycle comparisons across classes. m4 same subsequence q17→305→5473: shorter-action relative difference .000547453→.000362003, much slower than longer-action convergence .000377078→.0000115176. m6 other symmetry subsequence q37→1405 shorter error .0116172, unlike q228→8658 (different parity, not a convergence rate). Shorter map has large momentum offsets in the longer chart, e.g. +9.25576 (m4 latest), +60.85160 (m8 latest), +142.73474 (m10 latest). These are normalized offsets, not physical divergences. Relative action error of H may be dominated by its linear term. Mixed derivative discrepancies provide an independent control; clear residual differences for H, especially early generations of large m. No claim of full-pair convergence or universal map. m9 q61992 extended attempt timed out after one grid sample, so no full-cycle pair comparison for m9. The m7 extension finished its grid and is included.

## Direct composition on compatible endpoints

For generation j+1 take its independently computed stationary segment in the common chart of generation j with endpoints (X,Z)=(0,0),(.02,-.02),(-.02,.01). Use its actual intermediate CUT coordinates at n=i q_j, subtract i p_j in the lift; these are the candidate stationary joins. Independently solve m segments of R_j and one of R_(j-1) with these endpoints, using only their respective previous rational orbits as internal seeds, NOT the interior of the longer segment. Verify endpoint gradient matching, internal trajectory agreement, outer gradient agreement, product of canonical Jacobians against direct longer Jacobian. This tests branch compatibility at known joins; not an autonomous solver for the joins, not a fixed-point or eigenvalue test. Use common affine chart plus symmetric gauge (nonlinear gauge unnecessary for this identity; applying the same coboundary preserves matching and conjugates the Jacobian products). For m4…10 up to q=5473,3640,8658,2549,4289,6805,10301 respectively, 54 attempted cases, 53 succeeded; m9 q6805 case2 failed iterations and is excluded. Per-class successful counts 12,9,9,6,6,5,6. Across accepted cases:
- max |X| or |Z| of intermediate joins 1.01653855;
- max normalized momentum mismatch at joins 8.36935e-26;
- max normalized interior-coordinate discrepancy 1.80101e-24;
- max normalized outer gradient error 5.09630e-26;
- max entry discrepancy of full composed Jacobian 1.13797e-22 (binary128, no interval certification);
- min internal pivot .5187954739914202.
In particular the composition leaves the small comparison square: join coordinates reach ~1.02, versus comparison half-width .125. A small square cannot serve as an invariant numerical domain for the operator. Extending the pair comparison to the actual intermediate domain, not just increasing polynomial order on a small square, is the next important step. The exact finite-generation composition is verified on sampled compatible branches; this does not prove RG convergence or stability. No new critical parameters or Planck constant inference.

## Reproduction

Actual /tmp/klin122, GCC14.2.0 libquadmath, NumPy float64 summary. Source hashes verified against git hash-object: pair.cpp 8f845ac0449c2100b64480d13269103fc4a20d4c, report.py f022c23791b8083f2323888249b1371b3e71414d, compose.cpp 89dab522667007f115686ab9e1843fc18ba395d1. Reuse 119 seed10_10301_0.txt. Build g++ -O2 pair.cpp -lquadmath -o pair. Run ./pair m maxq 4 .125 > mM.log with respective completed maxq above; python report.py. Generate header sed '/^int main/,$d' pair.cpp > surface.hpp; g++ -O2 compose.cpp -lquadmath -o compose. Run ./compose m maxq > cM.log with maxq listed in composition section. COMP columns m,gen,q,k,extent,join,dist,outer_first_error,outer_last_error,jac_error,minpivot. ROW columns m,gen,q,i,j,N then ten quantities (action, two gradients, three Hessian entries, pivot, residual, symmetry, iterations) per map. All deterministic. No literature novelty claim.
