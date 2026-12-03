# 97. Резонансна межа та спектральний відбір масштабу дії

2026-12-03. Продовження 34,65,95,96. PROVEN within ideal one-port coupled-mode model: inverse construction of two fixed dispersions implementing prescribed shift profiles at a common carrier, uniqueness of compatible positive carrier in oscillator benchmark, local scale inference from ratio of independent dispersion coefficients, energy balance and nonselection by passive scattering. VERIFIED: numerical phase/shift and time-domain controls. OPEN: self-consistent particle-wave coupling, actual finite curved wave boundary, spontaneous mode selection and state-independent action. No fundamental hbar derived; no manuscript changes.

## 1. Physical model and conventions

Consider an ideal translationally invariant boundary mode of frequency b(K), where K is tangential wavenumber (inverse length). At each K use one lossless external port, temporal convention exp(-i omega t), decay rate gamma>0. Positive-frequency envelope equations:
da/dt=(-i b(K)-gamma)a+sqrt(2 gamma)s_in,
s_out=s_in-sqrt(2 gamma)a.
Normalize |a|² as energy and |s|² as power. Direct differentiation proves d|a|²/dt=|s_in|²-|s_out|². The decay in a is energy returned to the port, not internal dissipation. For monochromatic forcing,
r=s_out/s_in=(Delta-i gamma)/(Delta+i gamma), Delta=omega-b(K).
The pole is below real omega axis; |r|=1 for real omega. This is an ideal one-port model, not a fabricated material or full Maxwell solution. Need a real-field negative-frequency completion if used beyond complex envelope approximation. General coupled-mode theory: Fan, Suh, Joannopoulos, Temporal coupled-mode theory for the Fano resonance in optical resonators, JOSA A 20, 569–572 (2003), DOI 10.1364/JOSAA.20.000569 (publisher abstract/metadata checked). Resonant shifts of either sign in photonic crystals: Large negative and positive optical Goos-Hänchen shift in photonic crystals, Optics Letters 43, 2803 (2018), https://pubmed.ncbi.nlm.nih.gov/29905693/ (abstract checked). Do not claim the specific designed bands below are physically demonstrated by those sources.

Continuous reflection phase locally phi=pi+2 arctan(Delta/gamma). Thus
tau=partial_omega phi at fixed K=2 gamma/(Delta²+gamma²)>0,
ell=-partial_K phi at fixed omega=tau b'(K).
This is the usual stationary-phase displacement, and equals exact packet centroid for a momentum-diagonal ideal multiplier after averaging over the angular spectrum (96). It may be negative if b' is negative. Delay is positive even for negative spatial shift. No claim that an actual finite curved interface is exactly diagonal in K.

## 2. Inverse design with fixed boundary law

For each side j=f,a let target shift ell_j(u) be from 34 with u=K/kappa, kappa=omega/c (nondispersive incident wave, chosen physical assumption), H_j(u)=integral_0^u ell_j(v)dv. Choose reference omega0>0, kappa0=omega0/c, common gamma>0 and define once and for all
$$ b_j(K)=\omega_0+\gamma\tan\left[\frac{\kappa_0 H_j(K/\kappa_0)}{2}\right]. $$
This is an inverse-designed dispersion, local where |K/kappa0|<1 and |kappa0 H_j/2|<pi/2; can restrict to compact interval on which b_j>0. No claim of local-material realization, global analytic extension or finite-domain eigenmodes. At omega0, Delta=-gamma tan(kappa0 H_j/2), so
$$ r_j(\omega_0,K)=-\exp[-i\kappa_0 H_j(K/\kappa_0)],\quad -\partial_K\arg r_j=\ell_j(K/\kappa_0). $$
This reproduces the full target local profile, not just leading coefficient, in the boundary scattering model. The frequency is prescribed at DESIGN stage; dispersions then remain fixed when probing other frequencies. Neither omega0 nor gamma is varied between impacts. The minus sign is constant reflection phase and does not affect shift.

## 3. Uniqueness of compatible carrier for oscillator

Use f=id, A(q)=k q, B(p)=2p, k>0. From 34/96,
ell_f(u)=-k R asin(u)/sqrt(1-u²)=-k R u+O(u³),
ell_a(u)=2R(asin(u)-u)=(R/3)u³+O(u⁵).
Two sides have different lowest nonzero powers. In the bands constructed above, b_f(K)=omega0+B2 K²+O(K⁴), b_a(K)=omega0+B4 K⁴+O(K⁶), B2=-gamma k R/(4 kappa0), B4=gamma R/(24 kappa0³).
At any omega>0 whose regular interval contains K=0, write a=omega/omega0, d=(omega-omega0)/gamma. The leading coefficients of actual shift divided by target coefficients are
$$F_f=a/(1+d²),\qquad F_a=a³/(1+d²).$$
If both match, F_a/F_f=a²=1, so omega=omega0. Conversely full profile match there by section 2. This is an exact uniqueness result within this model for the prescribed pair of functions, not uniqueness of a cavity eigenfrequency or dynamical attraction. A single flat leading coefficient has a second matching root omega0+gamma²/omega0 (not necessarily full-profile match). Two independent laws remove this ambiguity.

More general inference without reference to design formula: independently supplied local dispersions with a common b(0), common gamma, b_f=b(0)+B2 K²+..., b_a=b(0)+B4 K⁴+..., B2<0<B4. The ratio of target cubic/linear coefficients is -1/(3k). The ratio of produced coefficients is 2 B4 kappa²/B2. Hence necessary compatibility
$$ \kappa_*²=-B2/(6kB4),\qquad h_{\rm eff}=P_0/\kappa_*=P_0\sqrt{-6k B4/B2}. $$
The units of B4/B2 are length². Absolute matching of at least one coefficient (including gamma and detuning), higher coefficients and physical branch validity are additional requirements. Arbitrary dispersions need not satisfy them. This gives a conditional independently measurable material/geometry-dependent action, not a universal constant; changing k, B2, B4 or P0 changes it. In the inverse-designed model the ratio simply recovers the previously chosen omega0/c. No circular claim of derivation of fundamental Planck constant.

## 4. Numerical controls actually executed

Local /tmp/klin97/resonator.py, saved unchanged under scripts/97. NumPy 2.3.5, SciPy (imported; no optimization used), float64, deterministic. R=c=k=gamma=1, omega0=20, all values in consistent normalized units, u 601 equally spaced points [-.15,.15]. For fixed bands sweep omega; normalized L2 profile error ||ell_actual-ell_target||₂/||ell_target||₂:
|omega|flat|arc|
|---:|---:|---:|
|18|.811373774|.854442402|
|19|.492943126|.571742133|
|19.9|.006037763|.024807880|
|20|2.22576e-16|1.02156e-16|
|20.05|.007299754|.005074196|
|20.1|.018984622|.005161096|
|21|.509398990|.420519420|
|22|.791813358|.733265553|
Maximum abs(|r|-1) across all samples 3.33e-16. At omega0, maximum absolute phase multiplier error 3.56e-15, max absolute shift error 8.33e-17 flat and 2.17e-19 arc, independent central difference of reflection phase (du=1e-6) shift errors 1.65e-10 and 3.53e-10. Reference bands at sampled K: flat [19.8861579674,20], arc [20,20.0004247516]; local poles stable and band positive. For small u the numerical primitive H_a uses Taylor through u^8 for |u|<.03 to avoid cancellation; exact formula elsewhere. These errors are model numerical consistency, not measured scattering accuracy.

Time-domain control: unit input power switched on at time zero, u=.1, flat side, exact solution in rotating frame a=sqrt(2 gamma)/(gamma-i Delta)*(1-exp[(-gamma+i Delta)t]), s_out=1-sqrt(2 gamma)a. 1201 time samples [0,12]. Max absolute instantaneous balance discrepancy 1.29e-15. At t=12 for omega 19,20,21, |s_out|=1.0000026378,.9999895521,.9999936129; stored |a|²=1.0463112197,1.9949504548,.94613465795. In each case monochromatic output tends to SAME incident frequency, unit reflected power. The resonator accepts other frequencies; it is not a frequency attractor or absorber. A monochromatic wave's frequency cannot change in a linear time-invariant scattering system. Numerical gamma=1 means 12 decay times here; tiny amplitude differences are transient. No full ray trace or curved-wave cavity eigensolve in this study.

Reproduce: OPENBLAS_NUM_THREADS=1 python research/scripts/97/resonator.py. No seed. No full-wave cavity simulation; all numeric data derived from explicit model equations, not independent experimental evidence.

## 5. What remains for an intrinsic action

The compatible carrier condition gives one kappa at fixed boundary and target map. It does not dynamically force an arbitrary ray/packet to adopt it. A resonant cavity plus frequency conversion or an autonomous oscillator with feedback would add a mechanism; passive linear scattering alone cannot do that. A stable conservative Hamiltonian flow cannot attract an open set of initial conditions to a lower-dimensional invariant state under finite preserved volume; resonance locking on invariant regions is a different question. Need specify actual energy exchange and backreaction, not just add a filter or assume de Broglie relation. If the object is a classical wave mode with canonical complex amplitude a and action I=|a|² in action normalization, H=omega I and translation generator P=kappa I for a traveling mode (choose momentum sign convention); hence P/kappa=I is classical wave action, continuously variable with amplitude. In a stationary linear mode the frequency can be discrete but the action is not; selecting a frequency is necessary for this proposal but not sufficient to select a state-independent action. For matter waves P0 is particle momentum, not automatically the wave's translation generator; equality is an extra physical coupling condition.

Next candidate: an autonomous classical internal mode with nonlinear amplitude-dependent frequency and reciprocal coupling to a ray/clock, examine conserved total action or energy and frequency-locking equilibria as energy varies. Require no target h built into coupling and distinguish an elliptic locking island (no attraction) from dissipative selection with supplied pump/loss. Test whether h_eff inferred from independent phase and momentum is constant across different states and different boundary profiles. If it depends on conserved initial action or energy, document the negative result. Do not modify first manuscript; metallic direction remains deferred. 
