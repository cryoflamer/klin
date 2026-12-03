# 90. Золотий критичний клас квадратичного відображення клина

2026-12-03. Продовження 89. NUMERICAL: high-order golden rational cycles around a period-7 center, Greene threshold estimates and finite-size action scaling consistent with golden twist-map renormalization. PROVEN: parameter derivative of stationary discrete action, as in 89 with quadratic f. OPEN: physical branch admissibility, exact critical curve, extremal branch characterization, actual cantorus flux. No claim of new universal exponent or derivation of Planck constant.

## 1. Map and search

Use f(x)=x+x²/2, inverse sqrt(1+2P)−1, canonical (P,Y), t=sqrt(1+2P)−1+Y. F(P,Y)=(u,sqrt(1+2u)−1−t), u=k f(t)−P. Regular inverse branch P,u>−1/2. G=F^7, parent continued from Research 78 period-7 point. At k=.901 parent P≈−.452556429,Y≈0, linear rotation magnitude .38540543086. At k=.901, normalized initial radii .00308249,.00420975 give sampled frequencies −.38339440,−.38156945 (2048 returns), bracketing −ω*, ω*=(3−sqrt5)/2. Searched central fixed point and period-7 branch, chose latter for analogy to Research 89 satellite around period 5. Initial odd-q scalar root scans at k=.901 found 13,21,55,89. Continue with analytic parameter predictor, float64 step 1e−6; simple principal-angle winding fails beyond about .90115 for higher q because some one-return rotations pass −π. Float64 solver also loses accuracy for higher residues; use multiprecision. No assertion that failed samples show curve destruction.

Odd n=7q, start on Y=0, F^((n−1)/2) z lies on P=k f(t)/2. Scalar equation g(x,k)=0, differentiated through iterates as in 89, ∂_k F=(f(t), f(t)/sqrt(1+2u)). Analytic predictor x'=-g_k/g_x. For high q extrapolate/guess seed from adjacent convergents; refine with Newton. No target exponent used. Even q omitted (different reversor shooting), so not every Fibonacci denominator computed.

Use Φ(t)=t²/2+t³/6. Exact stationary cyclic action
W=Σ[2Φ((t_j+t_(j+1))/2)−kΦ(t_j)].
By stationary action cancellation W'(k)=−ΣΦ(t_j) on a differentiable periodic branch, as in 89. Set w=|W_A−W_B|, w'=sgn(W_A−W_B)(W'_A−W'_B). Do not identify w with actual minimal turnstile flux without additional conditions.

## 2. High precision experiment

Actual mpmath 36 decimal digits, Newton scalar residual <1e−29, up to16 iterations, step limit1e−4. 63 unique completed (q,k) pairs for q55,89,233,377,987,1597, worst recorded closure 2.34e−28. This count includes continuation and repeated-seed diagnostics, not independent statistical samples; winding independently checked at selected parameters, not every record. In particular final ten orbits at k=.90204825 have correct winding. Numerical primitive period check from full cycle minimum distance to initial point; for q1597 min separation 7.84e−5.

At k_ref=.90204825:
|q|n=7q|p|w|w'|positive R|
|---:|---:|---:|---:|---:|---:|
|89|623|34|6.52831704518247774e−10|2.42884554416063812e−5|.2297900997942562|
|233|1631|89|3.6132063045433225e−11|3.56386554846713049e−6|.2422061000540454|
|377|2639|144|8.66591060099656903e−12|1.38661049737148101e−6|.254815190174034|
|987|6909|377|4.55386214490683375e−13|1.93707763044345588e−7|.251445597207149|
|1597|11179|610|1.03877684281223833e−13|7.20482140062061124e−8|.2482520366407338|

At k=.902048 and .90204825, log-linear R interpolation to R=.25 gives estimates q377 .9020481380096925, q987 .9020482372249652. For q233 .9020485526709496 and q1597 .9020482595530924 the same formula is a short EXTRAPOLATION, not interpolation (q1597 also has actual R=.2983578687304275 at .9020485, so threshold is bracketed by sampled values .90204825 and .9020485). These are finite-period thresholds, not bounds on true k_c. Reference .90204825 chosen from convergence of residues, not by fitting exponent.

Independent float64 verification at k_ref: compute parent and normalized positive invariant quadratic metric from its linearization. For each point of the sampled orbit of G, lift the angular change by continuously following G along the segment from parent toward that point (64 subdivisions; choose negative branch for first tiny displacement, unwrap consecutive image angle differences). This resolves the principal-angle aliasing observed in search. All ten cycles yield −p within 8.8e−11 in total turns; max float64 closure 4.39e−11. At .902048 also checked q55,89,233,377,987 (all correct). Finite sampling of radial paths, not rigorous topological certification. Along sampled orbit, min P≈−.456879>−.5, but min t≈−1.15132<-1. Thus f'(t) changes sign along the trajectories (check min t and t at Y=0). The polynomial is well defined and exact map invertible locally as composition of reversors on regular P branch, but this is NOT evidence of global monotone twist or actual physical wall sequence. Physical wedge admissibility is a substantive unresolved issue, not just numerical tolerance. Current manuscript describes physical branch selection; this experiment is on functional quadratic map, not verified physical gravitational trajectories. No manuscript edits.

## 3. Scaling compared to lens

Use conditional finite-size ansatz from 89, w_j≈Λ^(−j)H(δ^j(k−k_c)), estimator ν=−log(w_b/w_a)/log[(w'_b/w_b)/(w'_a/w_a)]. For j separated by m steps, ratios estimate Λ^(−m),δ^m; same formula. At k_ref:

|q_a→q_b|steps|w ratio|log derivative ratio|ν|
|---|---:|---:|---:|---:|
|89→233|2|.05534667326259316|2.6511230867548|2.9683980817486115|
|233→377|1|.23983990590572893|1.622227380333007|2.9511848909759184|
|377→987|2|.05254914751120494|2.6584400261792815|3.0130790675672037|
|987→1597|1|.2281089786554113|1.6305488472847742|3.022870491941353|
|233→1597|4|.0028749447312378987|7.031895500705895|3.0001809472109926|

At k=.902048, 377→987 yields 3.0765350192482237; at .902049 yields 2.8266947323604334. Thus strong k_c sensitivity; no claimed statistical uncertainty or rigorous convergence. For 377→987, per-generation Λ≈4.3623 and δ≈1.6305. Known golden twist-map prediction α≈−1.414836, β≈−3.0668882, δ≈1.62795, Λ=|αβ|≈4.339, ν≈3.011722 (see Research89; independently checked indexed excerpt of Miguel/Simó/Vieiro, Effect of Islands in Diffusive Properties of the Standard Map for Large Parameter Values, https://www.academia.edu/84573950/Effect_of_Islands_in_Diffusive_Properties_of_the_Standard_Map_for_Large_Parameter_Values; not full-paper audit). Lens numerical two-step estimates 3.01559,3.01995,3.01736 from Research89, not re-executed in this experiment. Agreement of long-period quadratic-map estimates with lens and known theory supports but does not prove common scaling class. A finite-period action gap at the critical point is NOT a nonzero limiting flux; no supercritical convergence established here. The ratio and exponent are dimensionless, unlike absolute action. No fundamental ℏ selected.

## 4. Reproduction

Actually executed /tmp/klin90/wedge.py, roots.py, track.py, extend.py, high.py, and inline analysis copied into check.py. Saved numerical core and selected-root checks; early exploratory root searches/continuation scripts not needed to reproduce final values, seeds below. NumPy2.3.5 SciPy1.17.0 Numba0.65.1 mpmath1.3.0. Deterministic. To reproduce the key final data, use from research/scripts/90, OPENBLAS_NUM_THREADS=1 python high.py q seedA seedB 0.902048 0.90204825 > q.out. Seeds from actual converged .902048 roots (not guessed):
|q|seedA|seedB|
|---:|---|---|
|89|-.45687346437050762123612442714|-.452761737987347096901742971834|
|233|-.45687749164482340088306089635|-.452760482097117648062204307464|
|377|-.45687821350732243666996470935|-.452760069004042495282205868343|
|987|-.456877970386466273834698181791|-.452760141991153763270988184043|
|1597|-.456877927812535890804608389094|-.452760166460565117079396560804|

Then python check.py directory_of_out_files. check.py is a consolidation of actually executed inline diagnostics and lifted-angle routine, not a claim that the consolidated file itself was rerun. Core scripts high.py and wedge.py saved unchanged. Additional parameter continuation q55 from .9015 to .9021, q89 to .90206, q233 to .90206, q377 near .902045–.90205, q987 .902048–.902049, q1597 .902048–.9020485. Initial high-q runs exceeded float64 accuracy, replaced with mp. No interval arithmetic. Next: physical branch audit of candidate cycle is priority; if inadmissible, select another regular island in physically allowed domain, then independently verify critical scaling. For purely functional family, investigate renormalization scaling functions and noble classes beyond exponent. No priority claim for golden universality.
