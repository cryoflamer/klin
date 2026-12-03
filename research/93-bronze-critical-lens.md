# 93. Бронзова критична послідовність лінзи та порівняння металевих масштабів

2026-12-03. Продовження 89,91,92. NUMERICAL: bronze rotation around same period-5 lens island, Fourier continuation, periodic pairs through n=19635, physically validated ray tracing, finite-size scale estimates. CONJECTURE: near-cubic exponent and proximity of parameter scale to metallic mean. OPEN: true critical parameters, limiting renormalization constants, annular twist and variational identification of branches, irrational flux. No manuscript changes.

## 1. Search

Same sine functional map P'=k sin(t)−P, Y'=asin(P')−t, t=asin P+Y; G=F^5, unit lens radius, center separation k. Bronze rotation −ω=−(sqrt(13)−3)/2, continued fraction [0;3,3,...], q_(j+1)=3q_j+q_(j−1). At k=1.487 the radial rotation scan is not monotonic (frequency magnitude .30160648 at center, .3020068 at r=.00734, .2963993 at r=.01386); no assumption of global twist. At k=1.4875 the target is bracketed on outer descending branch between radii .011 and .014 in normalized linear chart. Numerical frequency root using 8192 returns gives r=.012092395977957197. Fit Fourier harmonics −32..32 to a 4096-point orbit with phases −ωj mod1; use this as seed, not a circular approximation. Then apply parameterization method from 92 with bronze rotation, N65→129, continue by .00005. Independent off-grid check on 8N shifted nodes, physical h and flight margin monitored at all five intermediate steps. The continuation above critical region yields approximate collocation solutions only, sometimes large counterterms, not invariant circles.

|k|N|off-grid defect|area|minimum other-disk margin h|minimum flight margin|
|---:|---:|---:|---:|---:|---:|
|1.4875|129|1.259e−13|.0007346598732968643|.10300702|.08156141|
|1.4878|129|2.654e−9|.0009163317606340417|.09619188|.07580920|
|1.4878|513|1.488e−14|.0009163317606368308|.09619176|.07580913|
|1.4880|129|3.298e−7|.0010121383207702666|.09250958|.07270681|
|1.4880|513|3.177e−12|.0010121383528034606|.09250920|.07270623|
|1.48815|257|2.157e−6|.0010733318001656432|.09003956|.07061829|
|1.48815|513|4.093e−7|.0010733115041142275|.09003855|.07061753|
|1.48835|257|1.017e−4|.0011436262365870896|.08704344|.06807296|
|1.48835|513|1.168e−4|.0011430599462696814|.08700302|.06804492|

N513 refinements at .48825,.48845,.48855 fail with NaN in Newton trial iterates. No physical contact in accepted samples; numerical failure by itself is not proof of breakup.

## 2. Periodic orbit evidence

Shooting seeds from symmetry line intersections of N513 approximate circle at 1.48815 and its four images, sampled at 16384 phases. Float64 continuation step .000002; q3927 jumped to spurious roots at and after .488156 (separation of seed changes and anomalous residue). Discard these float64 outputs as final evidence. Reuse 89/gaps.py with 92/high.py at mp.dps=40. 28 completed unique pairs, 56 cycles, n=5q. Worst high precision closure 7.59967e−31, min initial-point separation for n19635 at reference 2.4799028e−5. Last requested high precision run for q3927 at 1.4881585 timed out after three completed values, then a separate run at 1.48815722 succeeded. Use only completed records.

At common reference k=1.48815722:
|q|p|n|w=abs(W_A−W_B)|w'|positive residue|negative residue|
|---:|---:|---:|---:|---:|---:|---:|
|33|10|165|4.2640161425212279131e−8|.00034982532615980631869|.160109260382933|−.161040065475369|
|109|33|545|1.350425281334836744e−9|.000037832116063725368174|.21603095064769|−.219710818818181|
|360|109|1800|3.1220668919329203924e−11|2.9667010922580461781e−6|.198276083084796|−.201125082337491|
|1189|360|5945|7.9218026966552257817e−13|2.530245074769130711e−7|.202853740919284|−.205907958635154|
|3927|1189|19635|1.9498019468816288121e−14|2.0855627188635635492e−8|.200301847281949|−.203259740732415|

Positive residues for q360,1189,3927:
k=1.488157: .193838164,.188073170,.155537242;
k=1.4881575: .204070901,.223359744,.276458573;
k=1.488158: .214841201,.265277462,.491923639.
Log-linear interpolation of positive residue ratios between 1.488157 and 1.488158 yields crossings q360→1189 at 1.48815712524395, q1189→3927 at 1.48815723522912 (both bracketed). Lower-order 109→360 crossing extrapolates to 1.48815840738, not bracketed. Reference selected near two highest crossings, not from imposing exponent. No certified critical bound. R≈.20 in these high periods, not golden .25. Positive branch may change stability at larger k.

Physical verification independently reconstructed rays at each state and evaluated true first collision, reflection and mirror as in 91–92. All 258540 sampled states from 28 pairs passed; min h=.08989343331988298, min 2Q−L=.0945092915906176, max discrepancy between predicted and ray-traced momentum/direction components 2.220446049250313e−15. All 56 cycles have expected winding −p in normalized parent chart (tolerance 1e−6), max float64 closure 1.863920143112597e−10. Numerical, not interval validation. No proof of variational extrema or annular twist.

## 3. Scaling and comparison

Same conditional finite-size ansatz w_j≈Λ^(−j)H(δ^j(k−kc)); action derivative exact on differentiable branches, W'=-Σ(1−cos t). Estimate Λ=(w_a/w_b)^(1/s), δ=[(w'_b/w_b)/(w'_a/w_a)]^(1/s), ν=ln Λ/ln δ, s generation separation. At reference:

|q_a→q_b|s|Λ|δ|ν|
|---:|---:|---:|---:|---:|
|33→109|1|31.57535779|3.41474019|2.81114977|
|109→360|1|43.25420717|3.39188808|3.08427661|
|360→1189|1|39.41106603|3.36129770|3.03057366|
|1189→3927|1|40.62875570|3.34883838|3.06506255|
|33→360|2|36.95628590|3.40329496|2.94733884|
|109→1189|2|41.28794515|3.37655825|3.05752509|
|360→3927|2|40.01527926|3.35506226|3.04779165|

Strong sensitivity: longest two-generation estimator ν=3.12992123 at k=1.488157, 2.94533861 at 1.4881575, 2.76936150 at 1.488158. Thus approximate 3.05 is conditional on selected reference, not evidence that bronze exponent differs significantly from golden/silver. At true critical point infinite-period convergence not demonstrated. Compare gold literature approximate constants from 89, silver two-generation q408→2378 from 92, bronze two-generation q360→3927 here:

|m|M_m|Λ|δ|ν|δ/M_m|Λ/M_m³|Λ/δ³|
|---:|---:|---:|---:|---:|---:|---:|---:|
|1|1.618034|4.339|1.62795|3.011722 (literature)|1.006128|1.024299|1.005695|
|2|2.414214|14.973646|2.443403|3.029233|1.012091|1.064144|1.026460|
|3|3.302776|40.015279|3.355062|3.047792|1.015831|1.110679|1.059556|

Golden rounded constants yield ν=3.011654, not exact literature value due rounding. M_m=(m+sqrt(m²+4))/2 is exactly limiting denominator growth q_(j+1)/q_j, from the characteristic equation of the recurrence, but δ is a dynamical relevant eigenvalue, not the same quantity by definition. Numerical δ/M_m within ~1.6% for these three choices. Λ is less close to M_m³. The residual Λ/δ³ deviates from unity by .57%,2.65%,5.96%, respectively. No exact cube relation established; the deviations cannot be interpreted as a trend in limiting exponents yet. Algebraically ν=3+ln(Λ/δ³)/ln δ, so near-cube and near-3 are the same observation, not independent evidence. Do not infer asymptotic m dependence from 3 points. The denominator-based conjecture δ_m≈M_m is a more independent lead. Prior research on renormalization for quadratic irrationals is well established: publisher abstract for "Renormalization group operators for maps and universal scaling of universal scaling exponents", Physica D, https://www.sciencedirect.com/science/article/pii/S0167278910002551 ; "Determining the critical transition for circles of arbitrary rotation number", https://www.sciencedirect.com/science/article/pii/037596019291009G. Full first paper unavailable in current web inspection; no verified bronze constants extracted and no novelty claim. Need independently compute higher-order crossings or compare standard map and verify true renormalization constants before fitting any law.

## 4. Reproduction

Executed local /tmp/klin93/bronze_scan.py, bronze_curve.py, refine.py, roots.py, track.py, high.py (identical to local 92/high.py), check.py. NumPy2.3.5, SciPy1.17.0, Numba0.65.1, mpmath1.3.0. Deterministic; saved scripts/93 with repository-relative imports. Run from scripts/93 with OPENBLAS_NUM_THREADS=1; python bronze_scan.py; python bronze_curve.py; python refine.py; python roots.py 1.48815; python track.py. Use ../92/high.py directly for multiprecision. Initial seeds for q33,109,360,1189 at k=1.488158:
q33 −.8882442328042448, −.8985725372982117;
q109 −.8881798160010257, −.8986076968482305;
q360 1.505297786739122, −.8881906069480616;
q1189 −.8881901493624431, −.8986061656497489.
Run python ../92/high.py q A B 1.488158 1.488157 1.4881575 1.4881585 1.488159 > q<q>.out.
q3927: python ../92/high.py 3927 -.88819082 -.89860533 1.4881575 1.488158 1.488157 > q3927.out (original included final 1.4881585 but timed out, omitted here).
For each q use converged roots at 1.488157 from q<q>.out as initial seed and call python ../92/high.py q A B 1.48815722 > f<q>.out. Run python check.py with .out files in cwd. Source paths only adjusted; no new manuscript changes. The full local exploratory float64 track contains rejected roots; only JSON records counted by check.py are accepted. No new quantum or actual irrational flux calculation.
