# 98. Автономне хвильово-частинкове зчеплення та симетричний масштаб дії

2026-12-03. Продовження 95–97. PROVEN for specified finite-dimensional Hamiltonian models: conserved translation momentum, phase-lock equilibria, symmetric two-mode beat locking with P/kappa=2mD, exact mean on centrally symmetric periodic components, explicit failure of state-independence outside selected momentum sector. NUMERICAL: independent reduced ODE integration and equilibrium root checks. OPEN: physical boundary realization, selection of balanced sector, global HB equivalence, physical carrier phase normalization. No fundamental Planck constant derived.

## 1. Physical motivation and scope

An ideal flexural beam obeys mu w_tt + B w_ssss=0 (B bending stiffness, mu linear mass density), hence positive frequency omega(K)=D K², D=sqrt(B/mu), units length²/time. See https://euphonics.org/4-4-1-dispersion-in-bending-waves-and-water-waves/ and "Waves in elastic bodies with discrete and continuous dynamic microstructure", https://pmc.ncbi.nlm.nih.gov/articles/PMC6894521/ (indexed descriptions of Euler–Bernoulli dispersion checked). This is a long-wave idealization; actual curved finite boundaries may not have this dispersion, and no such beam is installed in semicircle 34. Related Hamiltonian resonance trapping literature: "Models of Resonant Wave-Particle Interactions", https://doi.org/10.1029/2021JA029216 (abstract/search excerpt checked); Dodin and Fisch, Adiabatic nonlinear waves with trapped particles: I. General formalism, https://arxiv.org/abs/1107.3071 (abstract checked). No priority claim for wave-particle trapping.

Here x is a translation-invariant one-dimensional particle coordinate (line or periodic ring with commensurate modes), P its mechanical momentum, m mass; (theta,I) a canonical wave phase/action pair. This is a candidate local interaction along a boundary, NOT the full free-flight billiard, and P is not yet identified with magnitude P0 of bulk particle momentum. No hbar in equations. All numerical values normalized, not SI physical constants.

A particle locked to a single bare carrier phase satisfies K P/m=omega(K), hence P/K=mD for quadratic dispersion. A particle locked to a group velocity 2DK would instead have P/K=2mD. These are distinct. The latter also satisfies free-particle E/omega=P/K for the bare quadratic law, whereas carrier phase locking gives E/omega=(P/K)/2. Cannot silently equate phase and group velocities.

## 2. Single mode including reciprocal interaction

Choose autonomous Hamiltonian
H=P²/(2m)+DK² I+beta I²/2−g sqrt(2I) cos(theta−Kx), I>0, g>0, beta>=0.
Canonical form P dx+I dtheta=Q dx+I dpsi, psi=theta−Kx, Q=P+KI conserved. Reduced Hamiltonian
H_Q=(Q−KI)²/(2m)+DK² I+beta I²/2−g sqrt(2I) cos psi.
At psi=0 stationarity gives
P/K=mD+(m/K²)[beta I−g/sqrt(2I)].
H_II=K²/m+beta+g/(2I)^(3/2)>0 and H_psipsi=g sqrt(2I)>0, mixed derivative zero. Elliptic local minimum, no attraction. For any chosen I>0 the formula gives Q with that stationary point (not a selection of Q). At fixed Q monotone stationarity equation has at most one root. The amplitude-dependent frequency correction generally destroys state independence. The limiting weak correction at large K is not a derivation of universal action.

Actual numerical root tests for m=1.7,D=.23,g=.04,beta=.08, K=1,2,4,8 and I=.2,1,3 (12 equilibria, brentq tol1e-13, root deviation <1e-11 asserted):
|K|P/K at I=.2|I=1|I=3|
|---:|---:|---:|---:|
|1|.3106825596|.4789167389|.7712391162|
|2|.3709206399|.4129791847|.4860597791|
|4|.3859801600|.3964947962|.4147649448|
|8|.3897450400|.3923736990|.3969412362|
Bare value mD=.391.

## 3. Two-mode reciprocal beat coupling

Choose independent modes K_+=kappa+d, K_-=kappa−d, kappa>d>0; omega_±=D K_±². Define
H=P²/(2m)+omega_+ I_++omega_- I_-−2g sqrt(I_+ I_-) cos(psi),
psi=theta_+−theta_-−DeltaK x, DeltaK=2d, Deltaomega=omega_+−omega_-.
This is an autonomous four-wave-like phase-difference interaction, not the full dynamics of a physical beam. It is a legitimate classical Hamiltonian with exchange between the wave modes and the particle. Global common phase and translation symmetries give
S=I_++I_->0, Q=P+K_+ I_++K_- I_-.
Let J=(I_+−I_-)/2, theta_c=(theta_++theta_-)/2. Canonical one-form P dx+I_+ dtheta_++I_- dtheta_-=Q dx+S d(theta_c−kappa x)+J dpsi. Thus reduced canonical pair (psi,J), |J|<S/2, P=Q−kappa S−DeltaK J. Reduced H:
H_Q,S=(Q−kappa S−DeltaK J)²/(2m)+baromega S+Deltaomega J−2g sqrt(S²/4−J²) cos psi.
baromega=(omega_++omega_-)/2. Hamilton equations
Jdot=−2g sqrt(S²/4−J²) sin psi;
psidot=−DeltaK P/m+Deltaomega+2g J cos psi/sqrt(S²/4−J²).
This explicitly includes backreaction, not a prescribed external traveling potential.

At balanced actions J=0 and psi=0 the equilibrium condition gives
P*=m Deltaomega/DeltaK=2mD kappa,
Q*=P*+kappa S.
The beat velocity equals the bare group velocity at midpoint exactly for quadratic dispersion; a two-mode beat pattern is periodic, not a localized packet. Hessian at fixed (Q*,S) is diagonal with
H_JJ=DeltaK²/m+4g/S>0, H_psipsi=g S>0.
Thus there is an elliptic relative equilibrium and an open neighborhood of librations within this reduced sector. Linear frequency Omega_lib=sqrt[(DeltaK²/m+4g/S)gS]. No asymptotic capture or selection of Q*. P*/kappa=2mD, independent of S,g,d,kappa on this balanced equilibrium family (fixed m,D). Each kappa,d is a different selected two-mode truncation, not demonstrated simultaneous multimode dynamics on one finite physical boundary.

At Q=Q*, cancel the terms linear in J:
H_red=const+DeltaK² J²/(2m)−2g sqrt(S²/4−J²) cos psi.
It is invariant under central inversion (J,psi)→(−J,−psi), a canonical symmetry. For any nonconstant periodic libration whose connected level component is invariant under this inversion, symmetry maps the orbit onto itself by a time translation. Therefore integral J dt over its period vanishes exactly, so
< P >/kappa=2mD.
In particular this holds on all sufficiently small closed levels around the strict minimum. Larger components need the stated symmetry condition. This is energy independence within a fixed conserved sector, not an invariant instantaneous P/kappa for generic librations. The instantaneous momentum oscillates and wave amplitudes exchange. The symmetry also works for general even reduced coupling if it produces such a component.

Necessary dispersion condition: if for ALL positive K_± in an interval, balanced beat lock has P*/kappa=h0 constant with kappa=(K_++K_-)/2, then
omega(K_+)−omega(K_-)=h0/(2m)(K_+²−K_-²).
Thus omega(K)=C+h0 K²/(2m) on the interval. Conversely quadratic plus offset yields the same beat ratio. The bare carrier identity E_kin/omega(kappa)=h0 needs C=0. No claim that generic boundary dispersion has this form.

## 4. Difference from quantum energy-phase relation

At balanced equilibrium, actual phase rates theta_dot±=omega_±−g, so the beat difference is unaffected but mean carrier frequency is baromega−g=D(kappa²+d²)−g. Therefore
E_kin/omega_carrier=(2mD)/(1+d²/kappa²−g/(D kappa²)),
not generally 2mD. Exact equality would require extra condition g=D d² (or other physical correction); do not impose this to declare success. In a narrowband weak-coupling regime the difference becomes small. The total Hamiltonian energy also includes wave/coupling energy; it is not the particle kinetic energy used here. Hence neither full quantum dispersion nor quantum mechanics derived. Mode amplitudes remain continuous.

## 5. Numerical verification

Actual /tmp/klin98/locking.py, saved unchanged as scripts/98/locking.py (SHA256 6b54eff8e250f53855414b9a8c007be31c38e8d117c8941bc86a2570da6f1dc2), NumPy2.3.5 SciPy1.17.0 float64. Deterministic, no seed. m=1.7,D=.23,g=.04; beta=.08 for single mode only; d=.1. For kappa=1,2,4,8 and S=.2,1,3, set Q=Q* as explicitly selected symmetry sector, 12 equilibria and librations initialized J=.03S,psi=.1. Integrate reduced exact ODE by DOP853, rtol2e-11, atol2e-13, 4001 samples over 40 linear periods. Max energy drift ~1.07e-13, max abs psi .12323, all |J|<S/2. Equilibrium ratios all .782 within roundoff. Finite observation mean P/kappa differs from .782 by at most 1.85e-5; not exactly a whole number of nonlinear periods.

Energy sweep within ONE model and sector kappa=2,S=1,Q=Q*, initialize J=0 and psi in [.05,.2,.5,1,1.5,2]. Integrate 10 linear periods, locate successive positive-direction J=0 crossings, evaluate 4001 points over one measured nonlinear period:
|initial psi|energy excess|period|instantaneous P/kappa range|period mean|
|---:|---:|---:|---:|---:|
|.05|.0000499895842|73.33790285|.77966655–.78433345|.7820000000000|
|.2|.000797336886|73.41750109|.77271401–.79128599|.7820000000000|
|.5|.004896697524|73.86098992|.75945127–.80454873|.7820000000000|
|1|.01838790777|75.40906502|.74157066–.82242934|.7820000000001|
|1.5|.03717051193|77.82919143|.73251219–.83148781|.7820000000000|
|2|.05664587346|80.75432798|.73519461–.82880539|.7819999999999|
Energy excess varies by factor ~1133. Max energy drift 8.44e-12, max mean discrepancy 6.3e-14. These are finite periodic orbit tests not rigorous interval certificates. The exact theorem is conditional on central symmetry of component; no claim of global symmetry of all energy contours.

Actual carrier E_kin/(baromega−g) at equilibria for kappa=1,2,4,8: .9353094124,.8154142582,.7900941713,.7840079552 vs .782. This negative control is important: exact P/kappa relation not sufficient for exact energy-frequency relation.

## 6. Off-sector test and obstruction

Fix S=1, kappa=1 or 4, change only conserved Q=Q*+DeltaQ. Solve psidot=0 at psi=0 with brentq on (−S/2,S/2), xtol1e-14. Derivative of equation H_JJ=DeltaK²/m+2g(S²/4)/(S²/4−J²)^(3/2)>0, endpoints tend to opposite infinities, so unique root and positive Hessian for every finite Q. This is analytic existence/stability, not just numeric.
|DeltaQ|J*|P/kappa at kappa=1|at kappa=4|
|---:|---:|---:|---:|
|−.5|−.2738863544|.3367772709|.6706943177|
|−.1|−.06364746577|.6947294932|.7601823733|
|0|0|.782|.782|
|.1|.06364746577|.8692705068|.8038176267|
|.5|.2738863544|1.2272227291|.8933056823|
Thus other stable locked states have different ratios. Q and S are constants of motion; the conservative model does not drive an arbitrary sector to Q*. The mean constancy in the selected sector cannot establish a unique action across all initial conditions. m and D are ordinary mechanical parameters, no universality across materials or masses; a different m,D changes h0. This is a constructive conditional state-independent action ratio, not quantization, minimum action or fundamental Planck constant.

Next: determine whether actual boundary geometry and reciprocity of impacts can enforce equal counter/sideband wave actions and appropriate translation momentum (or a different physical constraint) without setting Q* by hand. A finite boundary breaks translation symmetry and may exchange momentum with its support; derive that map explicitly, including energy and reversibility. Investigate genuinely fixed multi-mode system with mode selection, carrier corrections, and coupling to HB return 34/97; don't identify this line model with full semicircle. Metallic scaling remains deferred. First manuscript untouched.

Reproduce OPENBLAS_NUM_THREADS=1 python research/scripts/98/locking.py. The final version was actually executed (including off-sector and energy sweep); initial run used deprecated trapz, replaced by trapezoid before final run. No full field or billiard simulation, no quantum computation, no physical experiment.
