# 111. Finite-spacing correction: interaction stiffness and pinning amplitude

2026-12-03. Continuation of 109–110. PROVEN for continuum pendulum: exact finite-time action, stiffness and next asymptotic term. NUMERICAL: 70 pairs of stationary 1/q orbits, pinning enhancement and corrected local kick diagnostic. FORMAL: replacement sqrt(K) by h, interpolation between integer spacings, first-harmonic kick approximation. OPEN: discrete pinning correction analytically, nonconstant-spacing effective map and criticality, independent physical billiards. No manuscript changes.

## 1. Exact continuum calculation

For X_tt=K sin X and excess energy e>0 let epsilon=e/K, k²=2/(2+epsilon), s=sqrt(K) d. Use complete elliptic integrals mathcal K(k²), mathcal E(k²) with parameter k². Exact rotation time s=2k mathcal K(k²). Euclidean action in turn units W=(integral of momentum - e d)/(4π²), W_inf=2 sqrt(K)/π². Thus V=W-W_inf=(2 sqrt(K)/π²)F(s), F=mathcal E(k²)/k-epsilon s/8-1. Differentiating gives ds/d epsilon=-k mathcal E/epsilon, F'=-epsilon/8, F''=epsilon/(8 k mathcal E). All identities apply to the continuum rotation family at fixed K. For s large and z=e^(-s), expansion of elliptic integrals:
s=ln(32/epsilon)+(epsilon/8)[2-ln(32/epsilon)]+O(epsilon² ln(1/epsilon)).
epsilon=32z[1+(8-4s)z+O(s²z²)].
F=4z[1+(3-2s)z+O(s²z²)].
F''=4z[1+(20-8s)z+O(s²z²)].
The correction is not a constant B times exp(-2s): it includes s exp(-2s). Direct exact elliptic-integral evaluation gave (F/(4z)-1)/z=-8.59058,-12.88073,-16.97246,-20.99435 for s=6,8,10,12 vs -9,-13,-17,-21; corresponding stiffness normalized coefficient -25.45296,-43.14385,-59.78979,-75.95540 vs -28,-44,-60,-76. Numerical controls support the expansion; no claim it is the discrete standard-map expansion.

## 2. Direct standard-map calculation

At the seven reference K from 108 independently solve the two symmetry branches of rotation 1/q for q=m-1,...,m+6,100,140. 70 pairs (140 cycles; 4424 full states). Float64 half-orbit tridiagonal Newton (201 parameter steps from zero for small q, continuum kink seed for q>=100), 45 decimal mpmath polish. Use W=sum[(x_(i+1)-x_i)^2/2+K(1-cos(2πx_i))/(4π²)] with x_(i+q)=x_i+1. w_q=|W_A-W_B|, Wbar_q=(W_A+W_B)/2. Max full stationarity residual 1.81e-46. No minimizer classification or interval arithmetic. Wbar_140 and w_140 are isolated proxies; not exact homoclinic limits. Average cancels a pure first harmonic between half-period symmetric centers, but not necessarily even harmonics.

|m|w_m/w_140|w_(m+1)/w_140|B_(m+4)|B_(m+6)|
|--:|--:|--:|--:|--:|
|4|2.258934|1.477930|35.66695|35.78638|
|5|1.661637|1.275903|38.47905|38.56789|
|6|1.386437|1.171897|41.36290|41.42897|
|7|1.240713|1.112430|44.20623|44.25564|
|8|1.156483|1.076004|46.95881|46.99602|
|9|1.104855|1.052616|49.60115|49.62936|
|10|1.071875|1.037086|52.12893|52.15047|

B_q=(w_q/w_140-1)exp(hq). The late-q values support a leading exp(-hd) correction to the isolated gap at each fixed K, but convergence not proved. h=acosh(1+K/2). For fixed h, q varies; across m h also varies. Do not confuse with the universal generation exponent. Note w_q measures difference of two stationary actions, not the first Fourier coefficient unless the effective potential is first harmonic. Higher harmonics and mixed interactions remain unresolved.

## 3. Corrected local kick diagnostic

Use M=m+rho, rho=1/M. The previous stiffness at mean spacing was D0=h²[Wmin_m-Wmin_140] exp(-h rho). Replace by D1=h² [Wbar_m-Wbar_140] F''(hM)/F(hm), a continuum-shape surrogate calibrated to one short integer orbit, not to the critical kick. Independent alternative D2=h² A_tail F''(hM)/4 with A_tail=[Wbar_(m+6)-Wbar_140] exp[h(m+6)], calibrated in longer-spacing regime. This uses exact elliptic function rather than truncating the expansion at small s. h replacement is formal and preserves correct discrete tail exponent. Interpolate the positive excess gap exponentially from integer periods:
w_star=w_140+(w_m-w_140)^(1-rho)(w_(m+1)-w_140)^rho.
Diagnostic L_pred=2π² w_star/D1. Compare to stored L_cross from 110, not to data used to calibrate D1 or w_star. No refitting to critical kick. Results:
|m|old L_pred/L_cross|D1/D0|w_star/w_140|new L_pred/L_cross|alternative D2|
|--:|--:|--:|--:|--:|--:|
|4|.47428181|.92790309|2.00162130|1.02309454|1.04834453|
|5|.60241313|.92053273|1.55906835|1.02028230|1.03679955|
|6|.70554593|.92914618|1.33883435|1.01664209|1.02744802|
|7|.78439859|.94190611|1.21636923|1.01296542|1.02010246|
|8|.84291499|.95426517|1.14317152|1.00977845|1.01455834|
|9|.88563925|.96474735|1.09721078|1.00724084|1.01049169|
|10|.91658838|.97312196|1.06731634|1.00531053|1.00755564|

Strong numerical improvement, now slight overprediction. Using w_m without interpolation instead gives ratios 1.154615,1.087405,1.052789,1.033239,1.021536,1.014258,1.009604. Using isolated w_140 with D1 gives .511133,.654418,.759349,.832778,.883313,.918001,.941905: stiffness alone insufficient. Important limitation: these are local normalized kick comparisons to the old logarithmic map criticality, not independent critical crossings of a new distance-dependent map. Effective shear changes when stiffness changes, and w(d) introduces additional derivatives in the kick. Cannot call the 0.5–2.3% actual error of a fully corrected map. All standard-map K references inherited, not new predictions of K_c.

## 4. Analytical lead for pinning

Continuum rotating solution can be written X=π+2 am(h t/k,k²) after formal sqrt(K)→h replacement. Distance to the closest complex singularity of the elliptic density is tau*=k mathcal K(1-k²)/h. For e→0, k mathcal K(1-k²)=(π/2)[1-epsilon/8+O(epsilon²)]. Thus formal exponential enhancement exp(4π² exp(-hd)/h) at leading order, i.e. B~4π²/h at small h if prefactors and discrete effects are subleading. This is a conjecture for discrete pinning, not a splitting theorem. In continuum the Fourier transform of the periodic dn² profile has a sinh denominator; ratio sinh(π²/h)/sinh(2π tau*) gives an illustrative normalized first-harmonic surrogate. Computed at M: 2.307324,1.703302,1.414756,1.259331,1.168748,1.113021,1.077378 for m4…10, larger than empirical w_star/w_140 (table above), hence not sufficiently accurate. Leading exponent alone gives 3.132917,1.930507,1.492866,1.289975,1.181849,1.118969,1.080202. Neither is an exact discrete derivation; no novelty claim for standard elliptic functions.

## 5. Reproduction and limitations

Python 3.13.5, NumPy2.3.5, SciPy1.17.0, mpmath1.3.0, deterministic. Actual run OPENBLAS_NUM_THREADS=1 python check.py, source scripts/111/check.py (nonoperative comments removed). 70 pairs, 4424 full states (7*(8*9.5+240)*2). Controls scripts/111/controls.py combines executed inline pole computation and independent float64 logarithmic solver (exception caught to allow both runs). The m4 first-pair crossing independently reproduced at .7731220396824604, against stored .773122039684218. m10 first-pair reference gave R=.102064070753 and .102062344668, but root bracketing ±.002 overflowed in undamped Newton; no independent precise m10 confirmation. Use stored 110 references with this limitation. No new binary128 scan. No continuum-to-discrete rigorous error bounds. No harmonic decomposition or actual corrected-map criticality yet.

Next: derive distance-dependent effective generating function, including derivatives of the pinning amplitude with respect to spacing and identify its higher harmonics by constrained stationary actions for continuously shifted kink centers. Then compute criticality of that map itself, and predict K_c without assuming it. No relation to fundamental Planck constant established.
