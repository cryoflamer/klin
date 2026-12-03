# 99. Рухомий класичний хвильовий пакет: усунення фіксованого сектора імпульсу

2026-12-03. Продовження 98. PROVEN (for the specified autonomous classical complex field and point-particle Hamiltonian on the line, sufficiently regular solutions): conserved total momentum and field action; exact centroid identity; traveling relative ground states in arbitrary momentum sectors; constrained energy minimum and stability modulo translation and phase; exact relation between bare particle kinetic energy and carrier frequency increment. NUMERICAL: reciprocal split-step integration, four traveling states, perturbed packet and discretization controls. OPEN: actual boundary realization in HB, origin of quadratic dispersion and mass dependence, quantization. No fundamental Planck constant derived.

## 1. Change of model and exact equations

Research98 held two wavenumbers fixed. Instead allow a classical wave field w(s,t) on the line and a mobile particle x,P (one mechanical dimension). Specify canonical field normalization: S=∫|w|² ds has units of action, and i w_t=δH/δw*. This complex Hamiltonian field is an assumed classical dispersive model (e.g. a positive-frequency envelope), not a derived full elastic beam with a moving defect, nor a matter wave postulate. D>0 has units length²/time; V has units frequency. All numerical parameters below normalized, no quantum constant.

H=P²/(2m)+∫[D|w_s|²+V(s−x)|w|²]ds,
i w_t=−D w_ss+V(s−x)w,
x_dot=P/m, P_dot=∫V'(s−x)|w|² ds.
Real smooth bounded V, sufficiently decaying H¹ fields with finite first spatial moment for centroid identities. The last equation is reciprocal coupling from the same energy, not prescribed forcing. Invariance under global field phase gives S>0 constant. Wave translation generator K_w=∫Im(w* w_s)ds (units momentum). Direct integration by parts gives K_w_dot=−∫V'|w|² ds, so Q=P+K_w conserved. Define X=∫s|w|² ds/S, kappa=K_w/S (signed mean wavenumber, not necessarily one Fourier peak). Continuity equation ∂t|w|²=−2D∂s Im(w* w_s) gives X_dot=2D kappa. This is the classical counterpart of Ehrenfest's centroid identity for a Schrödinger-type wave equation; no novelty claim for this or Galilean covariance. Related background G. Kälbermann, Ehrenfest theorem, Galilean invariance and nonlinear Schrödinger equations, J. Phys. A 37 (2004) 2999–3002, DOI 10.1088/0305-4470/37/8/011, indexed abstract verified; not a proof of the HB model.

Exact, without a selected Q:
P−2mD kappa=m d(x−X)/dt.
Hence over any T, mean(P)−2mD mean(kappa)=m[(x−X)(T)−(x−X)(0)]/T. For bounded relative centroid displacement (or o(T)), mean relation holds asymptotically; exact for return of relative centroid. Q and S imply separate limiting means in this case:
mean(P)=m Q/(m+S/(2D)), mean(kappa)=Q/(2Dm+S).
Their ratio is 2mD if Q≠0. Ratio of means is NOT mean(P/kappa) in general. At Q=0 both means vanish; quotient undefined. Bounded relative centroid is an assumption, not established for all orbits by wave shape stability.

## 2. Exact traveling family and constrained stability

Choose a localized binding potential V(y)=−2D/a² sech²(y/a), a>0. This is a chosen illustrative interaction, not obtained from the semicircle shift profiles. Real normalized ground state phi(y)=(2a)^(-1/2) sech(y/a), eigenfrequency epsilon0=−D/a². Direct differentiation verifies (−D∂yy+V)phi=epsilon0 phi. Factorization L−epsilon0=D A†A with A=∂y+tanh(y/a)/a and AA†=−∂yy+1/a² shows it is the ground state, simple kernel, spectral gap D/a² on orthogonal complement (by nonzero spectral correspondence of A†A and AA†). Even density gives zero mean force on the particle.

For ANY S>0, v real, x0 and phase chi,
x=x0+vt, P=mv,
w=√S phi(s−x) exp{i[v s/(2D)−(epsilon0+v²/(4D))t+chi]}.
Substitution into the coupled equations proves exact relative equilibrium (not merely matching velocities). At v≠0,
kappa=v/(2D), P/kappa=2mD.
There is no requirement Q=Q* as in fixed sideband truncation. Given arbitrary Q and S choose v=Q/(m+S/(2D)); both wave and mechanical momentum then partition dynamically at the relative equilibrium. This is existence of equilibria for all sectors, not spontaneous approach from arbitrary initial conditions. v=0 solution is regular with both P and kappa zero. Both signs of v allowed.

Define M=m+S/(2D). At fixed Q,S, set v=Q/M and w'=exp(−iv s/(2D))w. Completing squares gives
H−Q²/(2M)−S epsilon0 =
(P−mv)²/(2m)+⟨w',(L_x−epsilon0)w'⟩ ≥0,
where L_x=−D∂ss+V(s−x).
Equality iff P=mv and w'=√S phi(s−x) times a common phase. Thus all traveling states are global constrained energy minima, not merely linearized equilibria. If excess energy e is small, |P−mv|≤√(2me) and ||(1−Pi_x)w'||²≤e a²/D (Pi_x projection onto phi(s−x)); bounded V and the same quadratic-form bound also bound the H¹ norm of this perpendicular part. At fixed S, closeness of modulus of projection coefficient to √S follows from norm decomposition. These conservation estimates give orbital stability in the particle momentum and H¹ field-shape metric modulo common translation and global phase for as long as the Hamiltonian solution exists. No attractor, no claim of bounded first spatial moment or exact equality P/kappa during perturbations. Since kappa=(Q−P)/S, small e also bounds wave mean momentum. Existence/wellposedness of the general PDE not separately proved here; exact family exists explicitly.

## 3. Independent frequency relation and obstruction

The traveling family has carrier phase kappa s−omega t, omega=epsilon0+D kappa². The carrier frequency is a rate at fixed spatial s, not the phase rate along the moving particle; along x the phase rate is kappa v−omega. Taking bare particle kinetic energy E=P²/(2m), and subtracting rest carrier omega_rest=epsilon0 (can be shifted by a common additive field frequency), yields exact
E/(omega−omega_rest)=2mD=P/kappa for v≠0.
This improves the finite-sideband carrier discrepancy in 98. It is an incremental relation, not an absolute E=2mD omega for arbitrary V. The full conserved momentum Q and total excess energy of the composite give instead Q/kappa=2mD+S and (H−S epsilon0)/(omega−omega_rest)=2mD+S, which varies continuously with amplitude. The physical identification of bare particle vs composite observable is essential. Neither norm S nor action is quantized, and 2mD depends on mass and physical dispersion; there is no derivation of universal hbar. For different particle masses in the same field D, ratios scale with m. The equality is ultimately a consequence of the chosen quadratic dispersion plus co-motion, not independent evidence of quantum mechanics. A real HB would need to realize this classical wave equation and moving binding potential, connect its 1D mechanical momentum to P0 from 96–97, and demonstrate reflection phase, finite geometry and fixed shift profiles. The local model moves along a line; it does not implement free interior flight plus wall-only coupling.

## 4. Numerical test actually executed

Source scripts/99/packet.py, exact local version from /tmp/klin99. NumPy 2.3.5, float64, deterministic. Normalized m=1.7,D=.23,a=1, h_candidate=.782. Fourier pseudo-spectral periodic boxes L=100,N=2048 and L=200,N=4096. Step Strang splitting of full H into free and potential parts: potential subflow x fixed, w→exp(−i dt V)w, P→P+dt∫V'|w|²; free subflow x→x+dt P/m, FFT multiplier exp(−i dt D k²). Periodically minimum-image translate well (exponentially small tail at seam); approximate continuum line using large box. Field action and total momentum monitored independently by spectral moments; energy computed from H. No forced velocity, no fixed total momentum imposed other than initial data. Exact moving states initialized at x=0 with real sech packet times boost exp(iv s/(2D)), then integrate T=10 at dt=.01. At L=200:
|v|S|initial H|mean P/mean kappa|final field L² error vs exact|
|---:|---:|---:|---:|---:|
|.2|.3|−.0219565217391|.781999999999949|1.109e−6|
|.6|1|.4673043478261|.781999999999969|2.025e−6|
|1.2|2.5|4.5620434782609|.781999999999944|3.201e−6|
|−.45|1.4|.1582771739130|.781999999999829|2.396e−6|
Max energy drift 1.43e−11, Q drift 9.35e−13, S drift 5.90e−13, max abs P−2mD kappa 4.08e−13. Signed negative velocity ratio still positive. All exact-family errors finite discretization, not interval certification. This is a continuum field evolution test, not geometrical ray tracing.

Perturbed initial packet shifted by .15 relative to particle, initial particle momentum +.05 from v=.6, S=1; evolve T=20. L=200:
|dt|mean P/mean kappa|max abs P−2mD kappa|max energy drift|centroid identity defect|
|---:|---:|---:|---:|---:|
|.02|.7922183836071|.12236720|9.6472e−8|−3.54995e−7|
|.01|.7922184682200|.12236859|2.4134e−8|−8.87493e−8|
|.005|.7922184893740|.12236907|6.0346e−9|−2.21878e−8|
Identity defect = mean(P)−2mD mean(kappa)−m[(x−X)(T)−(x−X)(0)]/T, with trapezoidal averaging. Finite-time mean is NOT .782; endpoint relative displacement matters. Max observed |x−X|=.15 for all three runs, no conclusion about infinite-time behavior. At L=100 identity defect for dt=.005 was −2.42494e−6; box enlargement reduces spatial-wrap effect, finer dt shows expected second-order control. Q drift at L=200 ≤3.65e−13; S drift ≤2.49e−13. No long-time radiation/centroid bound claimed.

Reproduce OPENBLAS_NUM_THREADS=1 python research/scripts/99/packet.py and OPENBLAS_NUM_THREADS=1 BOX=200 python research/scripts/99/packet.py. Both commands actually executed (first before BOX environment option, default equivalent). No random seed. No full physical HB simulation, no quantum spectrum calculated. Manuscript unchanged. Next: derive actual mobile-boundary interaction (rather than a hand-chosen traveling well) or a finite boundary plus free-flight version that preserves the required phase and momentum relationship. Need independent origin of D proportional to 1/m if universality across species is desired; imposing D=h/(2m) is circular. Keep deferred metallic task unchanged.
