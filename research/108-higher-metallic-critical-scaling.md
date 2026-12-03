# 108. Вищі металеві класи стандартного відображення: відхилення від арифметичного масштабування

2026-12-03. Продовження 94 після контрольної точки 107. NUMERICAL: усі класи m=4…10, binary128 уточнення, додаткове покоління m=8,9,10, незалежний показник із похідної резидуа. CONJECTURE: systematic class dependence and possible separatrix asymptotics; no asymptotic law derived. OPEN: limiting critical parameters/constants, variational branch classification, analytical renormalization, cross-map comparison for higher classes. No manuscript changes.

## 1. Method and criticality

Use the standard map and half-orbit reflection symmetries of [94](94-standard-map-metallic-scaling.md), rotation number [0;m,m,...]=1/M_m, M_m=(m+sqrt(m²+4))/2. Convergent denominators satisfy q_(j+1)=m q_j+q_(j-1). W is the full periodic action, w=|W_A-W_B|, dw=∂_K w on the chosen stationary branches. For the gap computation subtract the common q(p/q)²/2 from both actions: W_red=Σ[(u_(i+1)-u_i)²/2-K cos(2πx_i)/(4π²)], since the linear displacement cross-term telescopes exactly. This reduces cancellation but still requires high precision.

The numerical critical parameter proxy is adjacent crossing R_q(K)=R_Q(K), R_q=max of two symmetry-branch residues. Do not impose the golden critical residue 1/4 on other classes. This is a finite-period diagnostic, not a rigorous bound on the irrational breakup parameter. Literature: A. Berretti and G. Gentile, Scaling of the critical function for the standard map: some numerical results, Nonlinearity 17 (2004), 649–670, DOI 10.1088/0951-7715/17/2/017, https://arxiv.org/abs/math/0305220 and https://art.torvergata.it/handle/2108/55466 (abstract and metadata checked). Their near-rational critical-function problem is relevant as m→∞ (rotation→0); no identification of their results with our generation exponents. Determining the critical transition for circles of arbitrary rotation number, Phys. Lett. A 163 (1992) 258–265, DOI 10.1016/0375-9601(92)91009-G (abstract checked) discusses residue-method improvements. No claim of novelty of higher-class critical thresholds or exponents; full literature audit needed.

Double precision continuation from K=0 in steps ≤.005 with step halving on Newton failure. Locate smallest-pair crossing with nontrivial residues (max>.02), then narrow brackets around previous crossing, Brent xtol2e-14. IMPORTANT: high-period double precision monodromy products become inaccurate, especially m9,10. They are seed estimates only. Example m10 highest initial double crossing .4501734189767138 vs actual binary128 refinement .45017307648071575516. Do not report double crossing as final. Continue both half branches independently from zero to seed K with tridiagonal banded Newton; save seeds in decimal. Refine every orbit with GCC __float128 (113-bit significand, ~34 decimal digits) and quadmath trig functions. Tridiagonal Thomas solve, undamped Newton max18, half residual threshold2e-32. Reconstruct full cycles, evaluate W_red, derivative, monodromy product, full stationary residual and ordered hull gap. Refine adjacent crossings by scalar Newton (central derivative with step1e-10, max9, residue mismatch target1e-16). Evaluate all orbits at final crossing and ±1e-8. Fixed seed branch choice, not a proof of global minimizing/minimax classification. Positive and negative residues and positive ordered hull gaps support continuation of distinct regular branches; code records lower action branch index and extrema of R, not the association between lower action and negative residue, so do not assert that association for this new run.

## 2. Crossing diagnostics

All adjacent crossing refinements below were computed, not inferred. Initial periods (m=4…10):
4: 17,72,305,1292,5473,23184;
5: 26,135,701,3640,18901;
6: 37,228,1405,8658;
7: 50,357,2549,18200;
8: 65,528,4289;
9: 82,747,6805;
10: 101,1020,10301.
Then extend 8→34840,9→61992,10→104030 (last two periods only, new crossing and sensitivity). Last three high-period controls are particularly important because m8…10 had only two crossings in the initial scan. For each class list crossing estimates in order of increasing periods:
|m|binary128 adjacent crossings (rounded)|last positive residue|
|---:|---|---:|
|4|.804764735755973; .804723562471907; .804725539971977; .804725441311679; .804725446277794|.179239212630246|
|5|.721032659583019; .721015602448117; .721016145560818; .721016128065553|.159769427687158|
|6|.647362879357581; .647356173708412; .647356321036747|.143660778073847|
|7|.584793947382807; .584791132539511; .584791177298598|.130345007980329|
|8|.532154187758708; .532152903873620; .532152919285599|.119272645680273|
|9|.487795249091143; .487794614140800; .487794620108218|.109971663129665|
|10|.450173414522144; .450173076480716; .450173079046931|.102071640904945|

Max final adjacent residue mismatch across initial/extended crossings 5.97e-17. Last reference K is NOT certified Kc. Last crossing changes for 8,9,10 respectively +1.54120e-8,+5.96742e-9,+2.56621e-9. The ±1e-8 sensitivity tests below are parameter perturbations, not confidence intervals.

## 3. Final action data and scaling

Raw last two periods at final references:
|m|q|w|dw|
|---:|---:|---:|---:|
|4|5473|7.3062832131543553129674469e-14|4.6840136349707330712065872e-10|
|4|23184|7.9296985119902167330723268e-16|2.1684376832404066117574762e-11|
|5|3640|1.5062124939352943804981464e-13|6.503702482360654516958535e-10|
|5|18901|7.9285659890232115257927663e-16|1.7665041631344149865471293e-11|
|6|1405|1.8057885119692622703121775e-12|3.0365219592562924673173956e-9|
|6|8658|4.9531936825236984632213442e-15|4.9985691702168279469092102e-11|
|7|2549|1.426954888351873247853266e-13|4.2522417549888431084827163e-10|
|7|18200|2.1470845672364268069070628e-16|4.3378972939013028625178635e-12|
|8|4289|1.3394134759702334216240321e-14|6.4341841253448482444633849e-11|
|8|34840|1.1495964453388641091776974e-17|4.1383469260589870833728441e-13|
|9|6805|1.4440781195151570164571145e-15|1.0406350055942147983318226e-11|
|9|61992|7.2948762436570414283854202e-19|4.2832016879623019878400996e-14|
|10|10301|1.7479432861319611316938767e-16|1.7880523409356895079362511e-12|
|10|104030|5.3346360929679512614116329e-20|4.7744173374880040592964888e-15|

Use same conditional one-relevant-field scaling as 94: Λ=w_q/w_Q, δ=(dw_Q/w_Q)/(dw_q/w_q), ν=lnΛ/lnδ, z=lnδ/ln M, η=lnΛ/ln M. These are finite-pair estimates and ν is not independently measured irrational flux exponent. Include earlier 1…3 for comparison (from 94, not new runs):
|m|Λ|δ|δ/M|ν|z|η|
|---:|---:|---:|---:|---:|---:|---:|
|1|4.3389196461|1.6279312086|1.0061168183|3.0116873303|1.0126725615|3.0498531234|
|2|14.8713408806|2.4415071513|1.0113053747|3.0241865937|1.0127550300|3.0627601845|
|3|40.1747210391|3.3442326199|1.0125521642|3.0592478397|1.0104405950|3.0911882074|
|4|92.138221927|4.265486996|1.006944888|3.118313766|1.004794066|3.133263168|
|5|189.972877317|5.159951267|.993715817|3.197510236|.996172965|3.185273252|
|6|364.570543312|6.001376254|.973889296|3.291717005|.985450415|3.243823890|
|7|664.601157368|6.779886300|.949556600|3.395674920|.973668616|3.306262101|
|8|1165.1162296134|7.4938097409|.9225301364|3.5056132589|.9615053457|3.3706658883|
|9|1979.5786402419|8.1478467741|.8944072991|3.6184606987|.9494900620|3.4356924732|
|10|3276.5932964689|8.7490860779|.8663302478|3.7320188773|.9379490073|3.5004434012|

The near-equality δ/M≈1 and near-cubic ν for first few classes are not sustained across measured classes. In particular δ/M crosses below 1 at m5 and declines to .86633 at m10; ν increases to3.73202. η increases while z decreases beyond m2. This is strong finite-period evidence against an exact class-independent exponent or δ=M; not proof about infinite-generation limits or large-m asymptotics. At m10, Λ/M³≈3.18116, much larger than 1. No simple exact cubic law.

Previous generation estimates at the reference crossing of that scan:
|m|previous δ|previous ν|latest δ|latest ν|
|---:|---:|---:|---:|---:|
|4|4.265280105|3.118401434|4.265486996|3.118313766|
|5|5.159196839|3.197836359|5.159951267|3.197510236|
|6|5.999224021|3.292231413|6.001376254|3.291717005|
|7|6.778000217|3.396083893|6.779886300|3.395674920|
|8|7.492091881|3.505992906|7.493809741|3.505613259|
|9|8.146201511|3.618794588|8.147846774|3.618460699|
|10|8.747491422|3.732321733|8.749086078|3.732018877|
For m4…7 previous ratio is evaluated at SAME final reference, for m8…10 at previous scan reference. Across latest pair ±1e-8, ν values:
m4 [3.118185196,3.118442339], m5 [3.197416062,3.197604412], m6 [3.291677960,3.291756050], m7 [3.395602237,3.395747605], m8 [3.505491233,3.505735288], m9 [3.618271091,3.618650314], m10 [3.731741081,3.732296692]. Not uncertainty bounds.

## 4. Independent stability-slope control

Using separately computed R values at K_ref±1e-8 define δ_R=R'_Q/R'_q by central differences. This is a different observable, not another algebraic rewrite of w, and not an independent orbit solver. Under a common relevant-field scaling and nonzero derivative of both scaling functions at criticality, δ_R and δ should converge to the same eigenvalue. Actual comparisons:
|m|δ from actions|δ_R from residues|relative difference δ_R/δ−1|
|---:|---:|---:|---:|
|4|4.2654869961|4.2655604895|1.7230e-5|
|5|5.1599512674|5.1600886267|2.6620e-5|
|6|6.0013762542|6.0020198474|1.0724e-4|
|7|6.7798863004|6.7803630796|7.0323e-5|
|8|7.4938097409|7.4941811908|4.9568e-5|
|9|8.1478467741|8.1481499722|3.7212e-5|
|10|8.7490860779|8.7493437646|2.9453e-5|
Also central finite difference of w at latest two periods agrees with analytic dw to max relative1.27e-7. These controls show that the deviation from M_m cannot plausibly be explained merely by using action derivatives instead of stability slopes, at tested generations. The equality is approximate, not proof of the scaling ansatz. R at criticality itself decreases over classes; do not use fixed R=.25 to find all thresholds.

## 5. Verification and reproducibility

Actual runs in /tmp/klin108. NumPy2.3.5, SciPy1.17.0, Numba0.65.1, GCC14.2.0 libquadmath, deterministic. 84 initial (m,q,K) pairs with two orbits each, 655008 full periodic states; 18 additional extension pairs, 1333542 states; total 102 pairs, 204 full cycles, 1988550 states at tabulated K values (excluding repeated evaluation during root solves and seeds). Maximum full stationary residual1.54556e-32, minimum ordered hull gap3.23428605e-8. Both positive and negative R at all tabulated pairs. No interval arithmetic, exact limiting criticality, global action-minimizer classification, or irrational flux calculation. Binary128 summation can lose digits in very small gaps; no claim of 26-digit relative accuracy in the printed gaps. The evidence relies on observed convergence and sensitivity plus independent stability slope control.

Scripts under research/scripts/108/; source identical to executed code except local Python import path '../klin94' replaced by repository-relative '../94'. Reproduction commands from scripts/108 (OPENBLAS_NUM_THREADS=1):
python scan.py 4 5 6 7 8 9 10 > scan.log
python seeds.py 4 5 6 7 8 9 10
for m in 4 5 6 7 8 9 10; do awk -v m="$m" '$1=="cross" && $2==m {print $5}' scan.log > roots$m.txt; done
g++ -O2 refine.cpp -lquadmath -o refine
./refine 4 5 > quad45.log
./refine 6 7 8 9 10 > quad610.log
mkdir -p extend; cd extend
python ../extend.py 8 9 10
for m in 8 9 10; do head -1 seed$m.txt | awk '{print $2}' > roots$m.txt; ../refine "$m" > q$m.log; done
The actual first roots extraction used equivalent Python split rather than awk; both produce same seeds. For final ratios, read each 'data' line columns m,p,q,K,w,dw,R,negativeR,res,order,lower. Group by K, use last pair sorted q, first K group is reference, second and third are minus/plus. Calculate δ_R and central w derivative from minus/plus values. No random seed. Full raw logs not uploaded in this checkpoint; sufficient deterministic algorithms and primary final numerical data preserved.

## 6. Next step

Initial deferred computation m4…10 completed with additional generation controls. Do not fit a limiting power law from only ten classes. The approach to rotation zero as m increases suggests a different analytical regime near the pendulum separatrix; examine the real critical function near rational rotations and separatrix-map/renormalization theory, distinguish arithmetic q growth from dynamical stability eigenvalues. In particular study δ from the derivative of residue and Λ from action scaling independently, and ask whether their class dependence can be derived from a renormalized return map. Before making strong universality claims, test higher classes on a different twist-map family (physically admissible sine lens where possible), not just the standard map. No connection to fundamental hbar established. The HB phase research remains paused as in 107. Manuscript unchanged.
