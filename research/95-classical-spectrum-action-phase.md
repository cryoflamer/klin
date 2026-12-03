# 95. Спектрально-геометричний пошук внутрішньої дії: класичний спектр і фазовий підйом

2026-12-03. Продовження 65,77,80,81,83–94. Металевий напрям 94 відкладено окремим записом у README (da7e302). PROVEN (conditional on smooth invariant circle/family): action cocycle reducibility and phase-spectrum formula; identifiability obstruction for relative spectrum on one torus. NUMERICAL: independent frequency/action measurements for 50 trajectories, nested sampling control, cocycle and eigenfunction residuals on silver and bronze Fourier curves. OPEN: physically supplied relative phase between tori, nonintegrable phase-sensitive spectrum, mechanism selecting h. No manuscript changes.

## 1. What is meant by a classical spectrum?

For a measure-preserving return G, the ordinary Koopman operator acts by U a(z)=a(Gz). It needs no h. On an invariant circle Z(theta), GZ(theta)=Z(theta+nu), theta mod 1, eigenfunctions exp(2πin theta) and eigenvalues exp(2πin nu). These are classical harmonics, not energy levels. On an ideal smooth regular annulus with nonconstant rotation nu(J), the n-th angular Fourier component is a multiplication operator by exp(2πin nu(J)); if nu' is nonzero on an action interval, that component has continuous spectrum there with respect to the smooth area measure, not a discrete energy ladder. This conditional observation does not assert the actual lens contains an entire smooth invariant foliation (KAM gaps/resonances possible).

The physical HB definition from 65 requires a specified boundary law and classical/quantum correspondence; it does not establish an independent wave phase. The regular lens is a test of its sine functional map, not a proof of quantum HB realization. For the exact linear oscillator HB example, the classical frequency is independent of amplitude, so its Koopman harmonics alone cannot determine the action spacing even in the simplest case.

## 2. Independent numerical test in the physical lens

Same F_f,k with f=sin and G=F^5 as 92. Fixed k=1.498 and 1.499, parent period-5 center and determinant-one linear normalizing C from 92/scan.py. Initial point z=z_c+C^(-1)(r,0), sample r² uniformly between (.0005)² and (.0024)², 33 and 17 points respectively. Iterate 65536 returns per trajectory; reconstruct all intermediate states and verify h>0 and positive flight lengths to the opposite arc before the original arc. Total 50*65536*5=16384000 reduced-map steps (not counting earlier pilot). No random seed. The complex observable v_1+i v_2, v=C(z−z_c), gives an independent signed dominant frequency f via Hann window FFT, followed by scalar optimization of the demodulated spectral peak within one bin on either side. Geometric J=area/(2π) from polar-angle sorted trajectory samples (shoelace), not using measured f. This area procedure assumes approximate simple star-shaped curves; not a certified invariant-circle construction. Independently evaluate B as Hann-weighted time average of total generating action for G, L=Σ_{j=0}^4 [2(1−cos((t_j+t_{j+1})/2))−k(1−cos t_j)]. Compare 65536 vs first 32768 samples. Ordinary unweighted mean in pilot was insufficient for the tiny differences of B; smooth window improves it. 

|k|number|f range|J range|max absolute full/half f difference|max relative J difference|max absolute B difference|
|---:|---:|---|---|---:|---:|---:|
|1.498|33|−.4203588913746553 … −.4180577869474891|1.2428017255153286e−7 … 2.771171568116066e−6|3.17686e−11|2.51804e−6|7.49401e−16|
|1.499|17|−.44339498068748007 … −.43937711816015145|1.24311136e−7 … 2.72554640e−6|3.36809e−11|6.73116e−7|5.55112e−16|

Minimum other-circle squared distance margin h=.1021877181,.0975783982; minimum flight margin .0818493931,.0780250969 respectively. Maximum polar sampling gap .00420186 and .00168735 radians. This is geometric admissibility of sampled iterates, not interval validation; finite observation cannot exclude small drift or very narrow resonance plateaus between sample points. Do not infer a rigorously continuous spectrum for the actual map from finitely many peaks.

Refine the same initial radius-squared grid by using every fourth point, every second point, and all points (identical endpoint trajectories). At k=1.498:
|sampled orbits|mean adjacent J gap|coefficient of variation J gap|mean adjacent frequency gap|max relative difference of spectral action secant vs mean adjacent geometric J|
|---:|---:|---:|---:|---:|
|9|3.3086142444556666e−7|.0150697782|.00028763805339578064|.0007181207|
|17|1.6543071222278333e−7|.0151737722|.00014381902669789032|.0002544017|
|33|8.271535611139167e−8|.0151998926|.00007190951334894516|.00008068185|

At k=1.499, 5,9,17 points yield mean gaps 6.5030881671e−7,3.2515440836e−7,1.6257720418e−7 and max secant errors .00575632,.00233909,.00083604. Exact factor two for mean spacing follows from fixed endpoints, not an independent dynamical result; the key is that the inserted trajectories give distinct, well-resolved intermediate frequencies and areas rather than a persistent spacing. Near-equal spacings are consequences of initial r² sampling and approximately quadratic area-radius relation; they are not an emergent h. At k=1.498 secant values across finest grid range 1.6685754e−7 to 2.7307520e−6: not a single number. This tests the Research80 identity J=dB/d(2πnu), under its smooth-family hypotheses, with measured spectral frequencies rather than prescribed Fourier rotation and independent geometry. B is mean generating action (not energy); secant is local mean action, not an energy-level gap. The endpoint-based means and the secant comparison are not proofs of differentiability of actual KAM family.

## 3. Exact action cocycle on a smooth invariant circle

Use regular canonical coordinates (P,t), t=asin P+Y. λ=P dt, dλ=dP∧dt. Exact generating action ℓ(z)=Σ L(t_j,t_(j+1)) for G obeys dℓ=G*λ−λ (see 80,82). Restrict to any smooth parameterized invariant circle Z(theta). Define a(theta)=P(theta)t_theta(theta), S=∫_0^1 a dtheta, B=∫_0^1 ℓ(Z(theta))dtheta. Then
$$ \ell_\theta(\theta)=a(\theta+\nu)-a(\theta). $$
Let χ be a periodic primitive of a−S, which exists because the integrand has zero mean. Integration, and taking the mean, gives the exact cohomology relation
$$ \ell(Z(\theta))=B+\chi(\theta+\nu)-\chi(\theta). $$
No small-divisor inversion required; works also for rational rotation on a smooth invariant circle if it exists. The primitive is defined up to a constant. For each arbitrary positive action h introduce the action-weighted Koopman operator (phase extension, NOT ordinary Koopman or physical quantum operator)
$$ (U_h g)(\theta)=\exp(i\ell(Z(\theta))/h)g(\theta+\nu). $$
It is unitary on L²(dtheta) and conjugate by multiplication by exp(−iχ/h) to exp(iB/h) times unweighted rotation. Explicit eigenfunctions g_n=exp(−iχ/h+2πin theta), eigenvalues
$$ \lambda_n(h)=\exp[i(B/h+2\pi n\nu)]. $$
All relative eigenphases on one circle are independent of h. An additive constant in ℓ changes the common phase; a change of generating primitive changes ℓ by a coboundary and conjugates the operator. For irrational rotation the labeled eigenvalues form a countable dense set, not a set of equally spaced energy levels. Even the labeled relative phases cannot identify h. No general statement that phase-sensitive spectral data of different tori or nonintegrable regions are h-independent. Introducing this phase extension for arbitrary h is consistent with exact local symplectic geometry; its existence does not select h.

A related known general program is prequantum transfer operators, F. Faure and M. Tsujii, Prequantum transfer operator for symplectic Anosov diffeomorphism, Astérisque 375 (2015), https://arxiv.org/abs/1206.0282; J. Echevarría Cuesta, Emergence of quantum dynamics from chaos: The case of prequantum cat maps, https://arxiv.org/abs/2209.02027 (both abstracts checked). Their Anosov/cat-map resonance results are not transferred to our mixed-phase-space lens; they start with a phase lift, not a derivation of its physical action unit. No novelty claim for Koopman/prequantization or this elementary cocycle argument.

## 4. Numerical cocycle check

Reused actual local N513 Fourier parameterizations from 92 at k=1.499, nu=−(sqrt(2)−1) and 93 at k=1.4878, nu=−(sqrt(13)−3)/2. Compute a on original nodes via spectral derivative of t, χ via integration of nonzero Fourier modes. Evaluate ℓ freshly at 8N shifted off-grid nodes, compare χ by Fourier interpolation at theta and theta+nu, independently verify GZ−Z_shift. For n=−2,0,3 and h/J=.1,1,10, evaluate eigenfunction residual with common B/h phase removed to reduce cancellation. This is a verification of the analytic formula, not a physical measurement of h.

|curve|J=S/(2π)|B|off-grid invariance defect|max cocycle residual|
|---|---:|---:|---:|---:|
|silver|2.7442378003162834e−5|−.24020736421158914|1.32117e−14|1.35031e−14|
|bronze|1.458387292174483e−4|−.2169281413976201|1.49880e−14|1.60462e−14|

Max eigenfunction residual across the three n:
|h/J|silver|bronze|
|---:|---:|---:|
|.1|4.921e−9|1.101e−9|
|1|4.922e−10|1.101e−10|
|10|4.922e−11|1.101e−11|

Residual scales with numerical cocycle error/h, not a physical preference for larger h. The two circles have different k; comparison is not a measurement of relative phase between them. h was varied deliberately, not obtained from the calculation.

## 5. Constructive next criterion

If the HB physical boundary law independently defines a measurable coherent phase (not the formal insertion exp(iℓ/h)), and one can identify a common spectral branch n across a family of invariant curves with continuously unwrapped relative phase φ_n, then the above proposed phase mechanism would predict
$$ \phi_n(J_b)-\phi_n(J_a)-2\pi n(\nu_b-\nu_a)=[B_b-B_a]/h. $$
Thus an independent phase observation and the already available B would estimate h from one pair, test it on other held-out pairs, and check invariance under gauge/common phase conventions. If only ordinary Koopman phases are used, the denominator vanishes identically; fitting those harmonics cannot give finite h. Need actual phase supplied by physical dynamics, not another arbitrary lift, choice of sampling, spectral cutoff, or EBK postulate in disguise. Absolute phases modulo 2π alone give integer ambiguity, so branch tracking or multiple independent phase measurements are essential. Alternative: investigate phase transport from physical HB boundary interaction, including whether the boundary law has an additional independent compact phase variable or geometric holonomy with its own curvature scale. On a regular exact symplectic disk there is no closed two-cycle flux integrality condition forcing a unique nonzero h; changing the topology or adding a wave law would be a new physical assumption. Do not assert that such a mechanism exists. The question is narrowed to phase-sensitive dynamics with independent phase normalization; minimal area, relative classical harmonics, and arbitrary action weighting have not selected an intrinsic h.

## 6. Reproduction

Executed /tmp/klin95/spectral.py 1.498 65536 33 and spectral.py 1.499 65536 17; actual local script import path changed to repo-relative scripts/92 in saved version. OPENBLAS_NUM_THREADS=1, deterministic. NumPy2.3.5, SciPy1.17.0, Numba (same runtime as 92); actual code saved in scripts/95/spectral.py. JSON records contain f, fhalf, J, Jhalf, B, Bhalf, physical margins etc. For cocycle.py use fine1.49900000.npy generated by 92 curve refinement and fine1.48780000.npy by 93/refine.py; arguments k and signed nu exactly 1.499 -0.4142135623730951 and 1.4878 -0.3027756377319946, respectively. Tested original local files, not re-generated for this experiment. Both source files saved with relative import path. No raw logs committed separately, no new quantum spectrum computed, no manuscript changes.
