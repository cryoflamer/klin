# 101. Гібридна гранична мода: компенсація маси через градієнтне зчеплення

2026-12-03. Continuation of 98–100. PROVEN in specified harmonic periodic lattices: conventional loading gives inverse total cell mass; gradient-mediated loading gives inverse guest mass with unchanged mediator parameters; common conditional action in long-wave limit, not at finite k; static single-guest perturbation does not create a new extended Bloch band. VERIFIED: independent finite-ring eigenspectra and finite-k group/energy ratios; single-defect finite-ring controls. OPEN: single mobile particle plus boundary wave, reciprocal co-motion and actual HB map, physical universality. No fundamental Planck constant derived.

## 1. Two distinct mechanical constructions

Let y_j denote a guest displacement (mass m) at each site j, and z_j a mediator displacement (mass M) at each bond/cell, spacing a. This is a periodically loaded boundary, not a single moving point particle. The guest's bare clock Ω>0 is mass-independent (e.g. identical ideal pendulum length as in 100), so its onsite stiffness is m Ω²; the mass dependence of that term follows from the chosen gravitational clock, not retuning a spring. All mediator parameters are fixed as m varies. Positive quadratic potential energies and positive masses give a conservative reciprocal linear mechanical model. No wave action scale is inserted into its equations. General background for hybridized acoustic metamaterial bands: “Acoustic metamaterials: From local resonances to broad horizons”, https://pmc.ncbi.nlm.nih.gov/articles/PMC4771441/ (review excerpt inspected), and “Widening, transition and coalescence of local resonance band gaps in multi-resonator acoustic metamaterials: From unit cells to finite chains”, https://www.sciencedirect.com/science/article/abs/pii/S0022460X21007173 (abstract/excerpt inspected). Neither is asserted to contain the specific result below. No priority claim.

Ordinary mass loading:
T=Σ(m y_dot²+M z_dot²)/2,
U=Σ[mΩ² y²/2+MΩ² z²/2+K(y−z)²/2+C_eff (z_(j+1)−z_j)²/2].
K>0, C_eff>0. At k=0 the lower eigenfrequency is Ω and its eigenvector is (1,1); the upper squared frequency is Ω²+K(1/m+1/M). Let b=2 sin(ka/2). First-order perturbation in b² of the generalized eigenvalue gives λ=Ω²+C_eff b²/(m+M)+O(b⁴). Thus D_ord=C_eff a²/[2Ω(m+M)]. For a hypothetical separate test particle of mass equal to guest mass m, with group co-motion, h_eff=2mD_ord=h0 m/(m+M), h0=C_eff a²/Ω. This does not cancel the mass. It is not enough merely to add inertia to the fixed boundary.

## 2. Gradient-mediated loading

Instead use potential
U=Σ[mΩ² y_j²/2+K(z_j−(y_(j+1)−y_j))²/2+K0 z_j²/2].
T as before. The difference coupling is a chosen ideal mechanical linkage; an actual device would require a linkage realizing this displacement combination. No direct spring between guests outside the mediator term. Keep M,K,K0,a,Ω fixed and assume K0>MΩ². After a phase change of the mediator Bloch coordinate, stiffness matrix and mass matrix are
B(k)=[[mΩ²+K b²,−K b],[−K b,K+K0]],
Mmat=diag(m,M).
At k=0 the lower eigenvalue is Ω² and its mode has z=0; upper eigenvalue (K+K0)/M>Ω². Both frequencies are positive for all k since the potential is a positive sum of squares. For the lower branch near zero, eliminate z from (B−λ Mmat)u=0:
z/y=K b/(K+K0−Mλ),
m(λ−Ω²)=b²[K−K²/(K+K0−Mλ)].
Put A=K+K0−MΩ², C_eff=K−K²/A=K(K0−MΩ²)/(K+K0−MΩ²)>0.
Simple eigenvalue implies analytic branch in b² at zero. It follows exactly that
λ=Ω²+(C_eff/m)b²−[K² M C_eff/(m² A²)]b⁴+O(b⁶)
as b→0 with fixed m>0. Consequently
ω=Ω+D k²+O(k⁴), D=C_eff a²/(2mΩ).
Thus the curvature is proportional to 1/m with ALL mediator parameters unchanged. The inertial participation of mediator in mass-normalized eigenvector is
f_M=M|z|²/(m|y|²+M|z|²)=M K² b²/(m A²)+O(b⁴).
It vanishes at zero despite nonzero effective stiffness C_eff: coupling transfers gradients, not uniform motion. This is the mechanism, and distinguishes this construction from ordinary mass loading. As K0→∞ the mediator is rigidly constrained and C_eff→K, so the construction reduces to direct guest springs; if K0=MΩ² then C_eff=0, no positive quadratic dispersion (excluded). Model doesn't require changing M with m.

If a particle of mass m were locked to the narrow-band group velocity of this mode, its bare momentum P=m ω'(k) and kinetic energy E=P²/(2m) would satisfy
lim_(k→0) P/k=lim_(k→0) E/(ω−Ω)=h0=C_eff a²/Ω.
These are conditional kinematic ratios, not an actual coupled-particle simulation. Here m is the guest mass repeated in every cell; identifying this branch with a wave following an isolated traveling particle is not justified. h0 depends on ordinary dimensional boundary parameters, not universal across devices. Finite-wavelength corrections depend on m; even the two ratios differ (see 100 general criterion). Explicitly if ω−Ω=D k²+F k⁴+O(k⁶) then
F=−C_eff a⁴/(24mΩ)−K² M C_eff a⁴/(2Ω m² A²)−C_eff² a⁴/(8Ω³ m²)<0.
P/k=h0+4mF k²+O(k⁴); E/(ω−Ω)=h0+6mF k²+O(k⁴), so equality is only a limit (nonzero small k).

## 3. Actual numerical checks

Executed /tmp/klin101/hybrid.py, source saved unchanged scripts/101/hybrid.py; NumPy2.3.5 SciPy1.17.0 float64, deterministic, OPENBLAS_NUM_THREADS=1. Normalized M=2, Ω=2, a=.4, K=3, K0=12, A=7, C_eff=12/7, h0=24/175=.137142857142857. No physical hbar used. Generalized eigensolver scipy.linalg.eigh with mass-normalized eigenvectors; group velocity from Hellmann–Feynman formula u^T B'(k)u/(2ω) for u^T Mmat u=1. Independent real-space periodic ring stiffness matrices, 64 cells each with two displacements; both frequencies at all Bloch k tested for two architectures and five masses (1280 frequencies total). Largest discrepancy 7.11e−15.

At k=.01:
|m|ordinary P/k|gradient P/k|gradient E/Δω|gradient host kinetic fraction|
|---:|---:|---:|---:|---:|
|.5|.0274284406077|.1371383268047|.1371360616842|1.17553166681e−5|
|1|.0457140186856|.1371404091108|.1371391851072|5.87760075920e−6|
|2|.0685708734715|.1371414502683|.1371407468359|2.93878598576e−6|
|5|.0979579605727|.1371420749643|.1371416838796|1.17551093977e−6|
|10|.1142839256415|.1371422831965|.1371419962934|5.87754894126e−7|

Gradient relative deviations from h0 at most 3.31e−5 for momentum and 4.96e−5 for energy. This is deterministic evaluation of finite-k ratios from actual eigenvectors and eigenvalues, not a fitted power law nor evidence for particle capture. At m=2 finite-wavelength control:
|k|P/k|E/Δω|f_M|
|---:|---:|---:|---:|
|.05|.1371076888499|.1370901075781|7.34759337989e−5|
|.2|.1365810564674|.1363008905527|.00117718126680|
|.8|.1283805337575|.1241814795697|.01921609521935|
|1.6|.1049041906142|.0913998067754|.08066697924300|
Script also reports m=.5 and10. Deviations are intrinsic finite-k corrections, not eigenvalue solver error.

## 4. Single localized guest: negative control

Do not equate periodic loading with one guest. Consider a different static impurity problem in the same normalized host parameters: host chain mass M, clock Ω, coupling C_eff between hosts; ONE guest y of mass m with clock Ω and a spring K/2(y−(z_1−z_0))² at one bond. There is no guest array. Compare to bare host plus uncoupled guest. Mass-normalized dynamical matrix is exactly a positive rank-one perturbation of their direct sum. By finite-dimensional interlacing, eigenvalue counts below any fixed λ differ from bare host counts by at most one (added guest contributes at most one, positive rank-one spring removes at most one). In infinite chain, the rank-one perturbation and one extra degree do not change essential spectrum (Weyl theorem); extended band remains [Ω²,Ω²+4C_eff/M] in squared frequency. This excludes a new extensive host band with a different curvature from merely attaching one static guest. Localized modes or resonance scattering may exist, but a localized mode does not define a new group velocity dispersion. This argument is for a fixed-in-space linear impurity, not a mobile nonlinear defect or time-dependent boundary.

Computed N64,128,256 host rings, m=.5,2,10, using full real symmetric matrices (9 runs). Max count difference 1 on 201 grid values over host band [2,2.725540575477] in ω. At N256 the largest guest-participation mode:
|m|frequency|guest kinetic fraction|IPR of mass-normalized vector|
|---:|---:|---:|---:|
|.5|3.75182056809531|.51731055125038|.38163034638383|
|2|3.25692143244186|.14299552547248|.36440252550483|
|10|2.02678958441049|.27415004118378|.07824316477494|
For m=.5 the dominant mode remains above band with same frequency and IPR already at N64, consistent with a localized impurity state. For m=2 the dominant-mode identity changes between N64 and N128; m=10 the dominant in-band IPR decreases as N increases (.35070,.16407,.07824), no asserted infinite-volume localization. Do not treat finite IPR alone as rigorous classification. Count comparison supports but is not the proof of essential-spectrum invariance.

## 5. Status and next step

The independent mediator can transfer stiffness without participating in inertia at k=0; this supplies a concrete mass-compensation principle in a collectively loaded boundary. It improves the direct equal-mass boundary construction of 100 but DOES NOT solve the single-particle problem. The required variable mass is replicated along the chain, not merely a particle moving through one fixed HB. Guest mass change changes periodic loading, while mediator and coupling parameters stay fixed. Co-motion and phase law of HB 96–99 have not been derived for this lattice. No quantum levels or universal constant found. Next: a truly mobile defect with reciprocal backreaction, distinguish its localized internal eigenfrequency from dispersion of translations of the entire coupled object; derive phase from physical clock/field and check whether it tracks mechanical or total momentum. If a local static impurity doesn't alter the extended branch, a mobile composite or nonlinear mode is essential for the proposed mechanism. Need avoid circularly inserting a universal action via phase normalization. Metallic research remains deferred, manuscript unchanged.

Reproduce OPENBLAS_NUM_THREADS=1 python research/scripts/101/hybrid.py. No random seed; no time integration or wave-packet simulation in this experiment. All results above derived from the stated model and the actual computed eigenvalues; not measured data.
