# 110. Critical metallic scaling of the logarithmic kink map

2026-12-03. Continuation of 108–109. PROVEN: common kick normalization and stationary equation of the specified map. NUMERICAL: independent residue crossings for m=4…10, second pair for m=4…6; approximate agreement of scaling with 108. OPEN: higher generations, h dependence, controlled conjugacy/reduction, prediction of physical critical K. No manuscript changes.

## Common map, not a different kick for each approximant

Take rho=1/M_m, r*=exp(-h rho), L=2π κ/(h r*) and let P=r/r*. Then P'=P+hL sin(2πt)/(2π), t'=t+m+rho-ln(P')/h. For rotation p/q let t_i=i p/q+phase+u_i (subtract the integer m per step), periodic u. Put s=exp[h(p/q-rho)]. Stationarity in the periodic deviations is

g_i=[exp(-h(u_i-u_(i-1)))-exp(-h(u_(i+1)-u_i))]/h + L s sin(2πt_i)/(2π)=0.

The factor s is essential: normalizing independently at each rational without correcting the kick changes the map and biases the crossings. The reduced action, with common multiplicative normalization and branch-independent terms removed, is
W=Σ{[exp(-h Δu_i)-1+h Δu_i]/(h² s)+L cos(2πt_i)/(4π²)}.
Its stationary derivative dW/dL is the cosine sum divided by 4π². The sign convention is opposite to g, with factor 1/s. The monodromy uses variables (t,-sP/h), with kick derivative v=-Ls cos(2πt), shear derivative z=exp(h Δu), hence J=[[1+zv,z],[v,1]], det J=1. Use max residue of the two branches. Reflection symmetry and half-orbit continuation as in 94.

## Results

For each class use h from 109 (rounded to 10 decimals), but solve the kick L independently. The initial float64 scan normalized each rational separately; its roots serve only as rough Newton seeds. Its high-period residue slopes were unreliable and are superseded, not reported as valid results. Corrected binary128 solver continues both branches from L=0 in steps <=.005; 45 damped Newton steps max, stationarity target 2e-32, scalar root Newton max12 with central step 1e-9 and residue mismatch target 1e-17. GCC 14.2.0, libquadmath, deterministic. R slope ratio δ_R, action slope ratio δ_W=(w'_Q/w_Q)/(w'_q/w_q), Λ=w_q/w_Q, ν=lnΛ/lnδ_W. All finite-pair proxies, not limiting exponents. Values below are rounded outputs.

|m|q,Q|L crossing|R|δ_R|δ_W|Λ|ν|
|--:|--|--:|--:|--:|--:|--:|--:|
|4|17,72|.773122039684218|.177616097314|4.264125562|4.244460983|92.135573861|3.128953171|
|5|26,135|.689487875431723|.159253354570|5.159616552|5.137575244|189.920154727|3.205831561|
|6|37,228|.617824308002025|.143470137765|6.001905867|5.978011081|364.478287387|3.298756691|
|7|50,357|.557771903947075|.130269647307|6.780370878|6.755260597|664.482049490|3.402049183|
|8|65,528|.507617066769675|.119240222650|7.494219161|7.468355217|1164.977402434|3.511486295|
|9|82,747|.465529938800587|.109956566541|8.148187721|8.121859671|1979.423024521|3.623941904|
|10|101,1020|.429925538682086|.102064070740|8.749373133|8.722755678|3276.420471904|3.737187873|
|4|72,305|.773238983277930|.179590564393|4.265763865|4.258217377|92.137686410|3.121980968|
|5|135,701|.689507643058055|.159858096829|5.160140606|5.154102228|189.981411797|3.199749240|
|6|228,1405|.617828606500335|.143680638355|6.002025408|5.997067572|364.579978849|3.293051262|

All final crossings mismatch <7e-18; full residual <1e-32; min ordered hull gap >3.35e-5; two branches have opposite residue signs. 10 crossings, 40 cycles at the crossing (plus perturbations and intermediate solves). No global minimizing/minimax proof. Later second pairs m7…10 not completed in this checkpoint (execution timeout after m6). The original float64 experiment is preliminary; no inference from its high-period values.

Compare 108 final δ_R: 4.26556049,5.16008863,6.00201985,6.78036308,7.49418119,8.14814997,8.74934376. For first pairs the largest relative discrepancy is about 0.034% (m4); last 3 classes are within 6e-6 relative. Λ likewise very close (m10: 3276.42047 vs 3276.59330). δ_W differs systematically from δ_R at these early generations; discrepancy shrinks for second pairs m4–6 (not a proof of limiting equality). Different generation comparisons do not certify asymptotic agreement. This is evidence for common critical scaling in these two twist maps, not evidence that kink reduction is unique or exact. Because critical h was inherited from 109, independently varying h is a necessary next control. In particular h→0 yields standard-map shear after rescaling and angle shift; universality alone does not validate the predicted physical kick from isolated-kink interaction. Need compare independent Lcrit with that predicted kick, and derive asymptotic balance separately.

## Reproduction

Source scripts/110/precise.cpp is exactly the executed corrected solver (blob cd4a2f09378414e75024719f0828c491e219e4c7). Build g++ -O2 precise.cpp -lquadmath -o precise. Arguments m h p q P Q seed_L. Actual first pairs:
4 .8694220281 4 17 17 72 .7733
5 .8254881882 5 26 26 135 .6895
6 .7843256164 6 37 37 228 .6178
7 .7472118708 7 50 50 357 .5578
8 .7142111465 8 65 65 528 .5076
9 .6849544175 9 82 82 747 .4655
10 .6589619381 10 101 101 1020 .4299
Second pairs:
4 .8694220281 17 72 72 305 .77323
5 .8254881882 26 135 135 701 .689506
6 .7843256164 37 228 228 1405 .617828
Output columns m,q,Q,h,L,Rq,RQ,mismatch,δ_R,δ_W,Λ,ν,wq,wQ,dwq,dwQ,max_full_res,min_hull_gap,negativeRq,negativeRQ. No interval certification or independent solver. No physical lens or wedge test yet.

## Independent shape control and physical kick prediction

Additional runs, same first pairs and same solver, independent variation of h:
|m|h|L crossing|R|δ_R|δ_W|Λ|ν|
|--:|--:|--:|--:|--:|--:|--:|--:|
|4|.1|.800974275585700|.179546389257|4.264778727|4.240591145|92.096808117|3.130637430|
|4|1.5|.751922459345748|.176027480105|4.263631219|4.249392049|92.172841158|3.126721591|
|10|.1|.447001524519552|.102110647398|8.749152519|8.726515358|3277.480768096|3.736593840|

Reproduce with arguments:
4 .1 4 17 17 72 .804
4 1.5 4 17 17 72 .752
10 .1 10 101 101 1020 .45
All three have residue mismatch <4.4e-20, full residual <1.2e-32 and positive order gap. m4 variation of h by factor 15 changes Lcrit by ~6.5% relative to h=1.5, whereas δ_R varies by ~0.027%. This is evidence of robust scaling, not exact equality. The initial h=1.5 seeds .72 (m4) and .39 (m10) caused Newton to approach the trivial small-residue regime without meeting the mismatch target. These outputs are INVALID critical estimates. Double precision scan found a nontrivial bracket .75–.755 for m4 and the corrected .752 seed converged. m10,h=1.5 continuation failed at L=.405 with step .005; finer scan through .405 did not locate a crossing. No accepted estimate for this case. The solver prints even unconverged scalar-root outputs: require small mismatch and nontrivial residues before accepting any run. No claim of exact universality.

Analytic control: Y=rho-(P-1)/h. Then Y'=Y-L sin(2πt)/(2π), t'=t+m+rho-ln[1+h(rho-Y')]/h=t+m+Y'+O(h) on bounded sets as h→0. Thus (up to a half-turn angle shift and the integer lift) the standard map is the h=0 limit. The family is a natural deformation of standard twist dynamics, so agreement of the scaling eigenvalues alone does not identify the kink mechanism uniquely.

Independent physical prediction from 109 is L_pred=K_eff exp(h rho). Use 109 measured K_eff/4 and 110 independently found critical kick (second pairs for m4–6, first pairs otherwise):
|m|L_pred|L_pred/L_cross|
|--:|--:|--:|
|4|.36673319|.474282|
|5|.41536846|.602413|
|6|.43590646|.705546|
|7|.43751550|.784399|
|8|.42787804|.842915|
|9|.41229158|.885639|
|10|.39406475|.916588|

This is an independent amplitude check, not an exponent fit. The leading two-body/first-harmonic kink model underpredicts critical kick by ~53% at m4 and ~8.3% at m10. Convergence toward 1 is plausible but not established. Next: independently derive the finite-spacing correction to interaction stiffness and pinning, investigate h→0/m→∞ combined regime, and test other physical maps. No relation to physical Planck constant.
