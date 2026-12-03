# 109. Сепаратрисні кінки та наближена логарифмічна карта

2026-12-03. Продовження 108. PROVEN: multiplier of the saddle, continuum pendulum rotation-time and leading interaction asymptotic, stationarity and primary residue of the specified reduced exponential-interaction model. NUMERICAL: two symmetry branches for rotation 1/q at critical-reference parameters m4…10 and five smaller K, isolated-transition gap and interaction diagnostics. FORMAL/CONJECTURE: reduction of standard map to a gas of separated kinks and logarithmic twist map; conditional leading K_c M→π². OPEN: controlled reduction, computation of renormalization eigenvalues δ_m,Λ_m from it, cross-map checks. No manuscript changes.

## 1. Source audit and distinct exponents

Standard map as in 94/108, x in turns, y conjugate momentum, angular coordinates X=2πx,Y=2πy (actions multiply by 4π²). At origin derivative has trace 2+K and determinant1, hence the positive logarithm of its expanding multiplier h=acosh(1+K/2), K=4 sinh²(h/2). Here h is dimensionless and NOT Planck's constant.

Carletti and Laskar, Scaling law in the standard map critical function. Interpolating Hamiltonian and frequency map analysis, Nonlinearity 13 (2000), DOI 10.1088/0951-7715/13/6/308, https://arxiv.org/abs/nlin/0003040, theorem1.1 page4 and lobe discussion pp8–11 inspected. They discuss logarithmic order-one scaling of Kcrit as real rotation approaches the fundamental resonance. Do not extend an unrestricted uniform lower bound to all nearby irrationals (dense rational resonances and arithmetic regularity are essential issues); nor infer a limiting coefficient or the generation eigenvalue δ_m from the stated logarithmic bound. Berretti and Gentile, Nonlinearity17 (2004)649–670, DOI10.1088/0951-7715/17/2/017, https://arxiv.org/abs/math/0305220, table5 and sections4–5 visually/textually checked: published critical K,R for constant tails 1…4 agree with 94/108 at their displayed precision; table5 gives for m4 K=.80472544,R=.17923. Their fixed-tail approach to rationals differs from varying the entire tail m here. They also report critical residues depending on the continued-fraction tail, and conjecture Brjuno interpolation. For metallic omega=1/M, Brjuno functional equation B(omega)=ln M+omega B(omega) yields B=ln M/(1-1/M) (regular continued fraction convention). Continuity of ln Kcrit+B at zero, if valid along these metallic rotations, would imply Kcrit M→constant; it does not determine that constant. Neither paper establishes our generation exponents from 108. Relevant separatrix splitting: Gelfreich, Lazutkin, Svanidze, Physica D71 (1994)82–101 DOI10.1016/0167-2789(94)90183-X; Gelfreich proof https://web.ma.utexas.edu/mp_arc-bin/mpa?yn=98-270. Carletti–Laskar lobe formula p9 cites angular area ~2ω0/π exp(-π²/h), ω0≈1118.827706. In turn coordinates this would give C=ω0/(2π³)≈18.04195514. Compare numerical gaps to that normalization as a diagnostic, not a proof identifying every computed orbit with a global minimizer or a particular lobe.

## 2. Continuum and formal reduction

For K small the stationary difference equation for X_n=2πx_n approximates X_tt=K sin X. In the continuous pendulum model with energy e above the separatrix (angular units), X_t²/2=K(1-cos X)+e. For one positive rotation, time
T=2 k_e K_ell(k_e²)/sqrt(K), k_e²=2K/(2K+e),
where K_ell is the complete elliptic integral of the first kind using parameter k_e². As e→0 at fixed K, K_ell~ln(4/sqrt(1-k_e²)) yields T~ln(32K/e)/sqrt(K) with additive o(1) at fixed K. Consequently e~32K exp(-sqrt(K)T). For the positive Euclidean action W_T=(4π²)^(-1)∫[X_t²/2+K(1-cos X)]dt over fixed endpoints X=0,2π (or any one-turn endpoints), dW_T/dT=-e/(4π²) by the Hamilton-Jacobi endpoint variation. Thus W_T-W_infty~(8sqrt(K)/π²) exp(-sqrt(K)T), W_infty=2sqrt(K)/π². This is a continuum result; replacing sqrt(K) by exact discrete h in the interaction exponent is motivated by the tail multiplier, not a controlled finite-K proof. Discreteness produces a pinning potential for kink center t (position measured in iteration units, periodic mod1). Approximate its first harmonic by U(t)=(w_inf/2) cos(2πt), where w_inf is the isolated-transition action gap. The first harmonic and two-body exponential interaction are model assumptions, not deduced uniquely from two symmetry phases.

Formal effective action for ordered transition centers t_i:
Σ [V(t_(i+1)-t_i)+U(t_i)], V(d)=A exp(-h d).
Stationarity gives V'(d_next)=V'(d_prev)+U'(t_i). Define I_m=A exp(-hm)>0 and r_i=exp[-h(d_prev-m)]>0. Then on positive-r branch the reduced map is
r_(i+1)=r_i+π w_inf/(h I_m) sin(2π t_i),
t_(i+1)=t_i+m-ln(r_(i+1))/h.
It preserves dr∧dt (constant multiple of the canonical form) because it is a kick followed by a shear. Its angle modulo1 has mean rotation M_m-m=1/M_m for an array of mean spacing M_m (conditional on representing the original rotation by one transition per turn). This is a logarithmic separatrix-type map with the SAME metallic tail, not the standard map itself. For integer spacing m, fixed points r=1, t=0 or 1/2, their residues are ±K_eff/4, K_eff=2π² w_inf/(h² I_m); derive trace 2−K_eff cos(2πt) directly. Compare to original rotation 1/m residue; only a surrogate until a controlled induced map/conjugacy is derived. Linearization about r=1 is not a proof of global validity near criticality. In particular the reduced map does not yet give δ_m or Λ_m. The interaction law and pinning amplitude are two independent physical scales.

Conditional large-m balance: if w_inf~C exp(-π²/h), A has only algebraic dependence on h, and log K_eff=o(1/h) along critical metallic family with h→0, then log K_eff=h m−π²/h+O(log h), with the O(log h) bound assuming power-law prefactors. Multiply by h: h²m→π², thus K M→π². This is a conditional leading asymptotic, not a measured limit or a theorem about the standard map. At m10 h²M≈4.385, far below π²; finite-m corrections are large. The condition log K_eff=o(1/h) must be established separately, e.g. by criticality analysis of the reduced logarithmic map. No fitting of generation eigenvalues.

## 3. Actual calculations

Use 94 standard.py and precise.py. At stored last K references from 108 (rounded to 15 decimals), solve two stationary symmetry branches of rotation 1/q: q=m,m+1,m+2 for m4 and q=m-1,m,m+1,m+2 otherwise, with float64 Newton continuation from K=0 at 201 equally spaced values, then 45-decimal mpmath polish. For q100,140 (even), initialize isolated transition with the lifted continuum seed x_i=(2/π)atan(exp[h q (phase_i−.5)]) and subtract unperturbed phase to obtain u; float64 solve at target K then polish. Residual and ordered hull computed by reused solver. Do not use large-q monodromy residues for criticality: those isolated periodic states are very strongly hyperbolic, and enormous matrix products are ill-conditioned. Wtilde(q)=min(W_A,W_B)+Kq/(4π²), w_q=|W_A-W_B|; Wtilde140 and w140 are finite-period proxies W_inf,w_inf, not certified homoclinic values. No proof of branch minimization over all possible paths.

|m|h|w140|w140 exp(π²/h)|h² M|
|---:|---:|---:|---:|---:|
|4|.8694220281|2.142489149545305e-4|18.2386376056|3.2020211764|
|5|.8254881882|1.169991789439034e-4|18.2239794326|3.5383853157|
|6|.7843256164|6.242023989242516e-5|18.2093255463|3.7908278434|
|7|.7472118708|3.338576220641914e-5|18.1958665872|3.9864753174|
|8|.7142111465|1.812262914681324e-5|18.1839549905|4.1435763739|
|9|.6849544175|1.003759731305104e-5|18.1735576736|4.2739640056|
|10|.6589619381|5.682987478167196e-6|18.1645064482|4.3853056851|

Independent q100 vs140 gap absolute differences from1.34e-40 to7.14e-33; at m10 relative ~1.26e-27. These are comparisons, not interval bounds. Define I_m=Wtilde(m)-Wtilde(140), positive in all cases, and compare I_(m+1)/I_m to exp(-h). Also compute formal K_eff from I_m and w140 with NO fit to residue. Observed primary residue is max of two R for q=m.
|m|I_(m+1)/I_m|exp(-h)|R_actual|K_eff/4|ratio model/actual|
|---:|---:|---:|---:|---:|---:|
|4|.43165|.4191937|.1768689985|.0746714270|.422185|
|5|.4486468998|.4380211035|.1575801873|.0885792048|.562121|
|6|.4647138585|.4564274052|.1418817108|.0959526445|.676286|
|7|.4799260736|.4736854094|.1289689410|.0985108847|.763834|
|8|.4942113756|.4895781649|.1182188537|.0979659942|.828683|
|9|.5075355028|.5041132078|.1091604515|.0956071391|.875840|
|10|.5199145906|.5173881367|.1014393842|.0922932299|.909836|
For m4 ratio from rounded raw W values (approximate). The model predicts only 42% of actual primary residue at m4, 91% at m10. This is a nontrivial quantitative diagnostic and demonstrates finite-m inadequacy, not universal agreement. Note critical residue at irrational-limit proxy in 108 is a DIFFERENT observable from R_actual of 1/m; they happen to approach one another numerically in this range. Replacing I_m by discrete second difference Wtilde(m+1)+Wtilde(m-1)-2Wtilde(m) as stiffness yields K_eff≈.36196,.39261,.40001,.39424,.38175,.36629 for m5…10; does not resolve finite-m discrepancy. It is an alternative stiffness estimate, not the exact exponential-model formula.

Five additional isolated-transition controls, smaller K independent of the critical references, q=2 ceil(42/h), q+40:
|K|q,q+40|w_(q+40)|w exp(π²/h)|
|---:|---|---:|---:|
|.3|156,196|2.17164877265776911005039e-7|18.1264572306308|
|.2|190,230|3.930144228438636676956284e-9|18.0995195105117|
|.1|268,308|4.429870127484502223840433e-13|18.0713450680685|
|.05|378,418|1.116512910393242467206143e-18|18.0568009660324|
|.025|532,572|1.315951199654505028418989e-26|18.0494156540939|
At smallest K prefactor differs from angular lobe normalization C by .04135%. q versus q+40 differences <=3.16e-42; values at cancellation floor not certified accuracy. No fit or new splitting theorem.

Total 51 pairs (102 cycles, 10270 full periodic states) counting all tabulated q and both symmetry branches; max full stationary residual <=1.42e-46 (actual largest printed ~1.41e-46, see logs). Float64 initial solve and mpmath45 polishing, deterministic. NumPy2.3.5 SciPy1.17.0, Numba and mpmath as in 94. Actual runs in /tmp/klin109 with imported /tmp/klin94. Source saved as scripts/109/kinks.py (repo-relative import and main guard), asympt.py, diagnostics.py (the latter extracted from the actual inline diagnostic). Reproduce OPENBLAS_NUM_THREADS=1 python kinks.py > kinks.log; OPENBLAS_NUM_THREADS=1 python asympt.py; python diagnostics.py kinks.log. No random seed. No new large convergent calculation, no physical lens tracing, no rigorous asymptotic or interval certification.

## 4. Next step

Solve periodic branches directly in the derived logarithmic map and test its critical curve and generation scaling for the same metallic tails. Use independent parameter variation of its kick, not simply Kcrit fitted from 108, and compare δ,Λ and their systematic deviation with the standard map. Check corrections to pairwise interaction and first-harmonic assumption if needed. Eventually compare to physical sine lens; no claim this reduction transfers to its geometry automatically. First manuscript unchanged; action-scale direction remains paused.
