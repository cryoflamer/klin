# 96. Граничний фазовий підйом голографічного більярда

2026-12-03. Продовження 34,63,65,95. PROVEN: exact action primitive of a boundary shift and explicit optical/eikonal length for the semicircle return, conditional on the assumed coherent phase multiplier; oscillator return phase coboundary and nonselection of action scale. VERIFIED: independent geometric ray trace, quadrature, Fourier packet centroids. OPEN: physical autonomous wave boundary mechanism, mode selection and particle-wave momentum relation. No manuscript changes. Metallic continuation remains deferred (README, da7e302).

## 1. Boundary phase and shift

Research34 local physical ray realization on semicircle radius R: after specular reflection apply shift s→s+ell(u) in oriented arclength s, preserve normalized tangent momentum u and outgoing normal sign. Let P0>0 be physical momentum magnitude, κ>0 optical wavenumber (inverse length), κ_parallel=κu. On a locally homogeneous flat interface the reflected angular spectrum is multiplied by exp(iφ(κ_parallel;κ)). With Fourier convention ψ(s)=∫a(κ_parallel)exp(iκ_parallel s)dκ_parallel, stationary phase gives displacement ell=−∂φ/∂κ_parallel at fixed κ. This is the known Artmann/Goos–Hänchen relation, not a new optical effect. See “Positive and negative giant Goos–Hänchen shift in a near-symmetric layered medium for illumination from opposite ends”, https://www.sciencedirect.com/science/article/pii/S0030401811012491 (indexed abstract/formula checked); “Reflection Mechanism of Dielectric Corner Reflectors: The Role of the Diffraction of Evanescent Waves and the Goos–Hänchen Shift”, https://pmc.ncbi.nlm.nih.gov/articles/PMC9280947/ (indexed excerpt checked). Pensive shift generating functions are known: Drivas, Glukhovskiy, Khesin, Pensive Billiards, Point Vortices, and the Silver Ratio, Forum of Mathematics, Sigma (2025), DOI 10.1017/fms.2025.10119, publisher page https://www.cambridge.org/core/journals/forum-of-mathematics-sigma/article/pensive-billiards-point-vortices-and-the-silver-ratio/760C9A9533AF05E8FCE0F8DDCCD27A37 (search excerpt checked). No novelty claim for Artmann or pensive generating actions.

Inversion on regular momentum interval:
H(u)=∫_0^u ell(v)dv, φ(u;κ)=−κ H(u)+C(κ).
The ray map is independent of κ for this constructed family of phase profiles. C(κ) is not fixed by ell; the shift imposes no condition on absolute reflection phase or frequency dependence of the additive constant. This does not prove that one passive local material supports the entire family; it is an ideal lossless momentum-diagonal boundary operator. Curved arc interpretation is a local arclength canonical/eikonal model, not an exact Maxwell/Helmholtz scattering operator on a finite curved boundary.

With a smooth localized input packet on the line, Parseval and s=i∂_(κ_parallel) in the Fourier representation give the EXACT centroid identity
Δ⟨s⟩=∫|a|²ell(u)du/∫|a|²du.
The central ray shift is its narrow-band limit. Thus coherent phase law and the ray shift can coexist at different κ without changing the classical map. The packet widths and interference phases need not agree. This is stronger than a stationary-phase plausibility argument, but only for this mathematical multiplier on the line.

For the canonical boundary one-form λ_phys=P0 u ds, shift S satisfies
S*λ_phys−λ_phys=P0 u ell'(u)du=d[P0(u ell−H)].
The phase at the translated packet center includes the tangential propagation contribution κu ell as well as reflection phase −κH. Its nonconstant part is κ(u ell−H), not κH alone. The physical primitive is P0(u ell−H), so the conditional conversion scale is
h_eff=P0/κ, dimensionless h=h_eff/(P0 R)=1/(κR).
This scale is not selected by classical boundary profile. At one fixed κ, if an independent unwrapped phase derivative is measured, h_eff=−P0 ell/(∂_u φ) where ell ≠0. This is an inference formula, not a derived constant. For a dispersive or ω-dependent profile the derivative must be evaluated at fixed κ; group delay requires more data. For nondispersive κ=ω/c and frequency-independent ell, ∂_ω φ at fixed κ_parallel=(u ell−H)/c+C'(ω); not necessarily positive, and adding common delay cannot by itself prove a causal passive implementation.

## 2. Exact semicircle phase length (new project-specific derivation)

Use notation of 34: p dimensionless oriented-ray distance, q outgoing direction parameter, Q(p)=sqrt(1−p²), v=(-cos q,-sin q), n=Jv, initial arc point R(p n−Q(p)v). Map T_AB: p'=A(q)−p, q'=B(p')−q. Let V_A'=A, V_B'=B, V_A(0)=V_B(0)=0. On physical alternating local branch cos q>0:
ell_f(u)=R A(−asin u)/sqrt(1−u²), ell_a(u)=R[B(−u)+2asin u].
H_f(u)=−R V_A(−asin u),
H_a(u)=R[−V_B(−u)+2(u asin u+sqrt(1−u²)−1)].
Differentiate directly to verify, both zero at u=0.

Length of first free segment R[Q(p)+p tan q], second R[Q(p')+p' tan q]. This follows from diameter hit y=−Rp/cos q, outgoing direction after flat reflection (cos q,−sin q), shifted diameter point y=Rp'/cos q. Thus
L_free/R=Q(p)+Q(p')+A(q)tan q.
Tangential momenta u_f=−sin q,u_a=−p'. Shift primitives divided by R:
D_f/R=−A(q)tan q+V_A(q);
D_a/R=−p'B(p')+V_B(p')+2[1−Q(p')].
The total phase length (free ray lengths + two shift primitives, no constant reflection phase or caustic/Maslov correction) is
$$\boxed{\mathcal L/R=2+Q(p)-Q(p')+V_A(q)+V_B(p')-p'B(p').}$$
If B is locally invertible, define type-one generating action W(q,q')=p'(q+q')−V_B(p')−V_A(q) with q+q'=B(p'). Then ∂_q W=−p, ∂_(q')W=p'. The exact length is R[2+Q(p)−Q(p')−W]. The sign is important: physical primitive on arc is P0 u ds=−P0R[p dq+dQ(p)], hence d(P0 mathcal L)=T*λ_phys−λ_phys. The map's action cocycle and coherent boundary phase agree up to sign convention, coboundary and constant. This provides geometric meaning for the phase lift of 95, with an independent optical conversion κ still required. For arbitrary analytic A,B the length formula does not require inversion of B; only type-one generating W does.

## 3. Exact oscillator obstruction

For f=id, A(q)=kq, B(p)=2p. Then
V_A(q)+V_B(p')−p'B(p')=kq²/2−p'²=(pq−p'q')/2.
Therefore on every regular branch trajectory
$$\mathcal L=R[2+C(p,q)-C(p',q')],\qquad C(p,q)=Q(p)+pq/2.$$
For N returns, total phase length 2NR+R(C_initial−C_final). For any closed orbit with N returns it is exactly 2NR, independent of amplitude and phase. This holds for all k with physical regular trajectory, not just k=1; k=1 gives the exact quarter rotation in (p,q−p) and all sufficiently small ellipses close after N=4. The exact sum is 8R. On bounded regular trajectories the mean length tends to 2R. The free path length alone does not have this property; the shift contributions are essential. For the uncorrected free flight, at k=1 and radius r in (p,q−p), sum of 4 returns is 8R+2R r²+O(r⁴) (expand Q and tan q); angle-dependent higher orders.

A formal ray-phase closure condition exp(iκ 2NR+iN(C_f+C_a))=1 would restrict κ (possibly a discrete set), not the classical action of the orbit; for zero reflection constants and N=4, κR=πn/4. This is not an actual cavity eigenmode condition; diffraction, focusing phases, finite boundary and other branches are omitted. There is no unique κ selected by this closure, and constants are not determined by the ray map. A classical wave cavity can select modes but selecting one mode and imposing particle-wave momentum proportionality would be additional physical structure. The oscillator is the exact HB benchmark, not an argument excluding all nonlinear or nonintegrable phase mechanisms.

## 4. Independent numerical checks (actually executed)

R=1. Python test.py uses actual vector ray intersection with diameter, reflection, translation, circle intersection, reflection, rotation along arc, reconstruct p',q', checks branch and analytic map, integrates ell by independent scipy.integrate.quad and compares H. For f=id and f=sin (B=2asin p) each k=.2,1,1.6, 101 initial points p=.08 cos(a),q=p+.08 sin(a), 303 returns for each f. Max discrepancy corrected length vs formula 1.33226762955e−15 and 1.11022302463e−15 respectively. This is geometric checking of an assumed coherent boundary primitive, not full wave propagation.

For exact oscillator k=1, 101 phases per radius, four successive returns:
|r|mean sum free lengths/R|min|max|max abs corrected length/R−8|
|---:|---:|---:|---:|---:|
|.005|8.000050001015643|8.000050000520837|8.00005000151021|1.78e−15|
|.02|8.000800260075357|8.000800133351468|8.000800386737945|3.55e−15|
|.05|8.005010174675546|8.005005212762743|8.005015134190103|1.78e−15|
|.1|8.020163685737268|8.02008361726066|8.020243715983806|3.55e−15|
|.2|8.082677599396321|8.081351616860022|8.084003076928813|3.55e−15|
505 closed-orbit tests, worst closure 6.10622663544e−16. Combined ray check 606+2020=2626 two-collision returns (5252 collisions); no random samples.

Fourier packet test (ideal homogeneous line multiplier, using flat and arc phase profiles as FUNCTIONS of u, not full curved-wave dynamics): N=32768 equispaced u in [−.8,.8), real Gaussian angular spectrum centered at −.3 or .15, amplitude width .003; inverse FFT after exp(−iκH(u)), coordinate s=2π fftfreq(N,du)/κ. For each of κR=1000,3000,10000 and both profiles and centers (12 tests), compare output centroid to weighted exact ell prediction. Values for all κ agree to floating roundoff:
|profile|u0|central ell/R|weighted ell/R|max centroid discrepancy/R|
|---|---:|---:|---:|---:|
|flat|−.3|.319404689064899|.319408158560512|2.91e−13|
|flat|.15|−.152291297019165|−.152292731443592|1.39e−13|
|arc|−.3|−.009385308030795|−.009386863198786|9.90e−15|
|arc|.15|.001136545553372|.001137244000112|1.41e−15|
Corresponding dimensionless h=1e−3,1/3000,1e−4; identical shift law, different coherent phase profiles. No selection of h in the constructed model. At fixed physical P0,R, h_eff scales accordingly. Gaussian tails at sampling interval edges negligible; centroid error numerical, not experimental accuracy or full-wave validation.

## 5. Interpretation and next step

The geometric HB map determines a phase primitive, not its units. An independent phase-bearing wave or internal dynamical clock is needed. This narrows the problem: a boundary mechanism that physically transports a coherent phase with a fixed, independently determined relation to momentum and frequency could select an effective action scale. One can test an independently specified boundary waveguide or cavity plus a concrete coupling to the ray dynamics. Do not postulate de Broglie proportionality as a derivation of Planck constant: for a matter wave P0=ℏκ is precisely the relation we seek to explain. Ordinary classical wave optics gives κ but no particle momentum scale from wave phase alone. The ideal multiplier is not proof of a passive boundary device nor of physical quantization. Nonlinear profiles, global phase matching, amplitude/caustic corrections and physically independent clock/phase selection remain open. No fundamental constant derived.

Reproduction: OPENBLAS_NUM_THREADS=1 python research/scripts/96/test.py. Actual /tmp/klin96/test.py saved unchanged. NumPy2.3.5, SciPy1.17.0, float64; deterministic. No full Helmholtz or Maxwell solve, no quantum energy spectrum computed, no manuscript changes.
