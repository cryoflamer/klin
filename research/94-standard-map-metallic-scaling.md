# 94. Незалежна перевірка металевого масштабування на стандартному відображенні

2026-12-03. Продовження 89,92,93. PROVEN: variational equation and parameter derivative of action, exact algebraic conversion between generation and period exponents under scaling hypotheses. NUMERICAL: independent standard-map computations for three metallic classes; approximate agreement with lens, distinct near-cubic exponents, δ/M close to one. CONJECTURE: weak dependence of the period parameter exponent z_m on metallic order. OPEN: exact limiting constants, higher metallic orders, proof of variational branch classification, analytical mechanism. No manuscript changes.

## 1. Standard map and algorithm

Use lifted x and momentum y (p below denotes rational numerator):
y'=y+K sin(2πx)/(2π), x'=x+y'.
The discrete action on q-periodic lifts with x_(i+q)=x_i+p is
W=Σ[(x_(i+1)−x_i)^2/2−K cos(2πx_i)/(4π²)].
The stationary equation is x_(i+1)−2x_i+x_(i−1)=K sin(2πx_i)/(2π). On a differentiable stationary branch W'=−Σ cos(2πx_i)/(4π²), since all coordinate derivatives cancel. Let w=abs(W_A−W_B), dw=sgn(W_A−W_B)(W_A'−W_B'). This is not the action per iterate. The rotation is p/q and the period q is primitive by coprimality. Use [0;m,m,...] for m=1,2,3 (golden complement to the lens convention, equivalent by symmetry of the standard map).

Rather than shooting a long orbit, write x_i=i p/q+φ+u_i with u periodic. Solve the tridiagonal stationary equations on half the cycle using reflection symmetry. Kind 0: φ=0, u_0=0, for odd q=2h+1 set u_(h+1)=−u_h; even q=2h set u_h=0. Kind 1: for odd q use φ=1/2 with same reflection; for even q use φ=p/(2q), unknown indices 0..h−1, u_(−1)=−u_0 and u_h=−u_(h−1). Restore full cycle by antisymmetry. This enforces two distinct symmetry phases, not a general search over all stationary solutions. Use exact rational phases reduced modulo one to avoid large angle cancellation. Float64 damped Newton with banded Jacobian, max50 iterations, residual <2e−14; continue from K=0 by 160 equally spaced values to the lower bracket or requested reference. Then refine at fixed K in mpmath 45 decimal digits using the same tridiagonal equations and Thomas elimination, max12 iterations, stopping residual <1e−39. Compute full periodic residual, W, W', monodromy residue R=(2−tr M)/4, and minimum adjacent gap of ordered hull points including wrap (sorted by unperturbed phase). All 54 pairs had lower action branch with negative residue and positive order gaps. This supports identification with minimizing and minimax branches but does not prove global minimality or Morse index; no such classification assumed as theorem. In particular w_j is a numerical action-gap observable; convergence to true irrational flux not independently checked here.

## 2. Critical parameter diagnostic

Float64 Brent crossing max(R_A,R_B) between adjacent convergents, no imposed common residue level, xtol1e−13. Initial coarse scan K step .005 for m2 and m3. Numerical crossing values:

|m|q_a→q_b|K_cross|positive R|
|---:|---:|---:|---:|
|1|1597→2584|.9716352490403593|.2499913824|
|1|2584→4181|.9716354654330055|.2501486127|
|1|4181→6765|.9716353886695949|.2500568037|
|2|985→2378|.957445340550135|.2274787035|
|2|2378→5741|.9574454179514821|.2275286031|
|2|5741→13860|.9574454057606903|.2275065146|
|3|360→1189|.8908635226574254|.2022350642|
|3|1189→3927|.8908634999783163|.2022292661|

The m3 crossing 3927→12970 failed with broad supercritical bracket, Newton residual 2.87e−7; not counted. High precision results at .890863502 have R_3927=.2022301905728207 and R_12970=.2022293631345781, close enough for scaling estimate; at .89086349 R_12970=.2021906467100823, at .89086351 R_12970=.2022551782196457. The reference .890863502 was chosen from crossing convergence, not to match lens or cubic law. The other reference values .971635406 and .957445408 likewise from crossing diagnostics. These are not rigorous bounds for irrational K_c. Literature checks: Chirikov standard map, Scholarpedia https://var.scholarpedia.org/article/Standard_map reports golden K≈.971635. Table 1 of “Critical invariant circles in asymmetric and multiharmonic generalized standard maps” (publisher https://www.sciencedirect.com/science/article/pii/S1007570413003481 ; accessible article copy https://www.academia.edu/114397156/Critical_invariant_circles_in_asymmetric_and_multiharmonic_generalized_standard_maps) gives residue-based .9716358(1), .957447(6), .89086(2), consistent with current estimates at that resolution (gold literature central estimate slightly differs from precise known threshold). Prior literature explicitly investigates renormalization for quadratic irrationals: “Renormalization group operators for maps and universal scaling of universal scaling exponents”, Physica D 240 (2011) 317–322, publisher abstract https://www.sciencedirect.com/science/article/pii/S0167278910002551. Abstract concerns simple integrable fixed points; do not identify its exponents with our nonintegrable critical constants. No verified prior numerical silver/bronze flux-exponent constants extracted, no claim of novelty.

## 3. High precision results and diagnostics

54 completed unique (m,q,K) pairs, 108 full cycles, 288680 total periodic states counting all parameters. Worst full stationary residual 3.1223090850132375e−40, minimum ordered hull gap 1.6432214134433138e−5. All 54 lower-action branches have negative R. Residual is not an interval error certificate. At references:
|m|q|w|dw|positive R|
|---:|---:|---:|---:|---:|
|1|1597|8.6005258166921030344524e−12|1.4504187572821300712401e−8|.2500615046876904|
|1|2584|1.9823544742124813880567e−12|5.4422356907994343366423e−9|.2501055348725538|
|1|4181|4.5681496857577285581791e−13|2.0416358409903272427806e−9|.2500786041902677|
|1|6765|1.0528311327155498452444e−13|7.6600697252469148888726e−10|.2500950070454045|
|2|985|3.2203819146281133286661e−11|3.3828449304682239616511e−8|.2274957490282063|
|2|2378|2.1656560670028773030772e−12|5.5539682602726023622062e−9|.2275203355417006|
|2|5741|1.4561876131450151188019e−13|9.1177092037222014996556e−10|.2275104450226450|
|2|13860|9.7919052816873854249162e−15|1.4969028282487802259625e−10|.2275145625107181|
|3|360|5.349988800283681020437e−10|2.1237888521442039316684e−7|.2022332921905055|
|3|1189|1.3316600801790932304946e−11|1.7675519874012069406359e−8|.2022291260199014|
|3|3927|3.3146989208526671457841e−13|1.4713021600398426885316e−9|.2022301905728207|
|3|12970|8.2507079952774065129607e−15|1.2247444537342063792359e−10|.2022293631345781|

Use single-step estimates Λ=w_j/w_(j+1), δ=(dw_(j+1)/w_(j+1))/(dw_j/w_j), ν=lnΛ/lnδ, conditional on the single relevant field ansatz from 89. Last three ratios:
|m|q_a→q_b|Λ|δ|ν|
|---:|---:|---:|---:|---:|
|1|1597→2584|4.3385408254|1.6278996398|3.0116280057|
|1|2584→4181|4.3395129551|1.6279532319|3.0118843018|
|1|4181→6765|4.3389196461|1.6279312086|3.0116873303|
|2|985→2378|14.8702370782|2.4414014373|3.0242501402|
|2|2378→5741|14.8720951027|2.4414874562|3.0242707412|
|2|5741→13860|14.8713408806|2.4415071513|3.0241865937|
|3|360→1189|40.1753336299|3.3436464614|3.0597047367|
|3|1189→3927|40.1743902531|3.3440978019|3.0593431829|
|3|3927→12970|40.1747210391|3.3442326199|3.0592478397|

Independent sensitivity sweeps (same deterministic algorithm, changed K):
|m|K|Λ final|δ final|ν final|
|---:|---:|---:|---:|---:|
|2|.957445400|14.8724147261|2.4415109325|3.0242622397|
|2|.957445420|14.8697302652|2.4415014784|3.0240731264|
|3|.890863490|40.1797377729|3.3442436961|3.0593428769|
|3|.890863510|40.1713769150|3.3442252348|3.0591844824|

Differences between classes are much larger than these observed sensitivities and last-generation drifts; this is stronger numerical evidence of class dependence than lens data alone, not a proof of limiting inequalities. Gold agrees with known ν≈3.011722. Lens two-step values in 89,92,93: ~3.01736,3.02923,3.04779; different estimates reflect finite-size corrections and critical parameter uncertainty. No exact cubic law and no exact δ=M supported.

## 4. Period-based form of scaling

From arithmetic q_j~c M_m^j and conditional dynamic scaling ΔK_j~δ_m^(-j), w_j~Λ_m^(-j), obtain
ΔK_j~const q_j^(-z_m), w_j~const q_j^(-η_m),
z_m=lnδ_m/ln M_m, η_m=lnΛ_m/ln M_m, ν_m=η_m/z_m.
These are exact algebraic conversions of hypothesized limiting exponential laws, not independent measured exponents. At reference using last ratio:
|m|δ/M|Λ/M³|Λ/δ³|z_m|η_m|
|---:|---:|---:|---:|---:|---:|
|1|1.0061168183|1.0242799854|1.0057116024|1.0126725615|3.0498531234|
|2|1.0113053747|1.0568736559|1.0218240651|1.0127550300|3.0627601845|
|3|1.0125521642|1.1151047159|1.0741462924|1.0104405950|3.0911882074|

Observation: z_m near 1.012 across first three classes, η_m variation larger. Conjecture of weak class dependence in z (or possible asymptotic z→1) must be tested at m>=4; neither exact common z nor asymptotic claim established. ν varies but near 3, and Λ/δ³−1 is increasingly nonzero in sampled classes. There is no derived fundamental constant or general universal billiard theorem. Next: higher metallic orders on standard map, and derive scaling from actual critical renormalization geometry, not fit three points; then transfer to physically admissible lens if useful.

## 5. Reproduction

Actual scripts in /tmp/klin94, saved unchanged to research/scripts/94/standard.py, cross.py, precise.py. NumPy2.3.5, SciPy1.17.0, Numba0.65.1, mpmath1.3.0; deterministic no seed. From scripts/94 with OPENBLAS_NUM_THREADS=1:
python standard.py 2
python standard.py 3
python cross.py
python precise.py 1 .971635406 > p1.out
python precise.py 2 .957445408 > p2.out
python precise.py 2 .9574454 .95744542 > p2s.out
python precise.py 3 .890863502 .89086349 .89086351 > p3.out
All commands actually executed. Raw full JSON logs not uploaded; principal values and complete deterministic reproduction schedule preserved. Source SHA256 local standard.py 67e475daf0fa744664decfa3d32471d6351b061b41e098db866ce34a473b1268; cross.py 3b0f6cec4b5aae2eafc501323b67582be3b4aa2ea1becd754383c294b25b9fae; precise.py 321be6e1bf3b59aab232ca6439d5f3b123f227a00feb94297649bcb434225bfd. No interval proof, no direct infinite-period transport simulation or quantum computations. No changes to manuscript.
