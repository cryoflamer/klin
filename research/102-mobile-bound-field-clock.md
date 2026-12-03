# 102. Рухомий локалізований класичний годинник: повний імпульс, фаза та дія

2026-12-03. Continuation 99–101. PROVEN within a specified 1+1-dimensional Lorentz-covariant classical complex scalar field with an ideal moving point interaction (symmetric trace at the defect): exact traveling relative equilibria, exact full energy/momentum-phase proportionality, explicit coefficient and obstruction to its universality. Conditional general result for smooth stationary nonlinear branches with continuous Noether action. VERIFIED: 45 parameter combinations, independent energy/momentum/action quadrature and distributional field equation checks. OPEN: derivation of this field from HB boundary mechanics, nonlinear selection of action, universal hbar, stability and regularization of the mobile point interaction. No manuscript changes.

## 1. New model and exact bound field

Unlike 101, there is ONE particle x(t) of bare mass m>0, not a periodic guest array. Introduce a complex classical field psi(s,t) (two real scalar components), speed c>0, inverse length mu>0, point coupling alpha with 0<alpha<mu. Assume Lorentz covariance of this auxiliary model; it is not a consequence of the nonrelativistic HB collision map. Action in ordinary physical units:
L= (1/2)∫[|psi_t|²/c²−|psi_s|²−mu²|psi|²]ds − [mc²−alpha |psi(x,t)|²] sqrt(1−xdot²/c²).
Field normalization chosen so ∫|psi_s|² ds has energy units; alpha is inverse length, not the wedge angle. No hbar or quantum dynamics assumed. Scalar coupling contributes to the particle dynamical mass m_dyn=m−alpha |psi(x,t)|²/c²; restrict to m_dyn>0. The local interaction in the action is a proper-time integral, hence covariant. General background: T. V. Dudnikova, A. I. Komech, H. Spohn, Energy-momentum relation for solitary waves of relativistic wave equations, Russian Journal of Mathematical Physics 9(2), 2002, https://arxiv.org/abs/math-ph/0508045 (abstract and bibliographic record https://portal.fis.tum.de/en/publications/energy-momentum-relation-for-solitary-waves-of-relativistic-wave-/ inspected; no claim that it derives this particular point-defect model). The Lorentz transformation of energy-momentum and of a scalar phase is known; the explicit calculation here is a diagnostic for this project, not a priority claim.

Varying the two real field components gives
c^(-2)psi_tt−psi_ss+mu²psi=2alpha sqrt(1−xdot²/c²) delta(s−x)psi(x,t).
For particle variation at the derivative cusp use the average of the one-sided field intensity gradients (symmetric point-interaction prescription), or equivalently impose vanishing net field force for the even rest profile. Formally d(m_dyn gamma v)/dt=alpha gamma^(-1) partial_s |psi|² evaluated with this trace. General existence, uniqueness, stability, and convergence from a smooth finite-size regularization not proved. For x=0, solution
psi=A exp(−alpha|s|) exp(−i Omega t), Omega=c sqrt(mu²−alpha²)>0,
A>0 with alpha A²<mc². The jump psi_s(0+)−psi_s(0−)=−2alpha psi(0) and smooth equation away from zero hold exactly. Average intensity gradient at x=0 is zero and m_dyn constant. Thus a rest weak solution with the specified trace exists for every m and allowable amplitude; rest field frequency is independent of m because a static defect has fixed coupling. No external driving.

Lorentz boost yields x=vt, |v|<c,
psi=A exp(−alpha gamma |s−vt|) exp[i(kappa s−omega t)],
gamma=(1−v²/c²)^(-1/2), omega=gamma Omega, kappa=gamma Omega v/c².
It solves the smooth field equation and the moving jump: coefficient of delta in c^(-2)psi_tt−psi_ss is (v²/c²−1)(−2alpha gamma)psi=2alpha psi/gamma. Average spatial intensity derivative remains zero; particle equation satisfied with constant v,m_dyn. Existence for all such speeds does NOT prove dynamical capture or orbital stability. The phase on the moving worldline evolves with frequency Omega/gamma, not omega (lab carrier at fixed s).

## 2. Independently compute total energy and momentum

The positive signed U(1) action for the phase exp(−i omega t) is
S=−c^(-2)∫Im(psi* psi_t)ds=Omega A²/(alpha c²).
S is a conserved Noether quantity for this symmetry, with dimensions action. It is continuous, and 0<S<m Omega/alpha² from m_dyn>0. It is not fixed by existence of localized mode. Field energy and momentum:
E_f=1/2∫[|psi_t|²/c²+|psi_s|²+mu²|psi|²]ds,
P_f=−c^(-2)∫Re(psi_t* psi_s)ds.
Particle plus interaction contributions E_p=gamma(mc²−alpha A²), P_p=gamma(m−alpha A²/c²)v. Bare mechanical four-momentum gamma m(c²,v) is NOT by itself the canonical particle contribution; interaction changes m_dyn. At rest E_f0=A² mu²/alpha, P_f0=0; net rest energy
E0=mc²+E_f0−alpha A²=mc²+Omega S.
Rest spatial field stress 1/2(|psi_t|²/c²+|psi_s|²−mu²|psi|²) vanishes pointwise away from defect; particle is at rest. Direct integration of boosted solution (or transformation of full stress-energy) gives E_f=gamma E_f0, P_f=gamma E_f0 v/c². Therefore
E_total=gamma E0, P_total=gamma E0 v/c².
With nonzero v:
$$\boxed{P_{\rm total}/\kappa=E_{\rm total}/\omega=E_0/\Omega=mc²/\Omega+S.}$$
For increments of energy above the rest state, E_total−E0=(E0/Omega)(omega−Omega). The ratio is independent of boost velocity exactly, for any allowed amplitude at fixed m,S. It is NOT independent of mass or amplitude. In contrast to 99, full energy including rest is used here and explicit Lorentz covariance is new. The spatial phase is generated by boosting a classical clock; the equality of ratios is a kinematical consequence of the common boost, not evidence of quantum mechanics.

Dispersion of this bound family omega²=Omega²+c²kappa² gives d omega/d kappa=v and long-wave D=c²/(2Omega), independent of m. Thus a mobile defect in this particular fixed field does not resolve inverse-mass curvature. All physical parameters alpha,mu,c stay fixed as m varies.

If subtract the bare reference four-momentum at the SAME velocity (including the interaction energy in the remaining cloud), then
(P_total−gamma m v)/kappa=(E_total−gamma mc²)/omega=S.
This is a mass-independent classical proportionality coefficient at fixed S. It is the action of the field, not a value dynamically selected by the model; the subtraction is a decomposition, not an independently observed universal particle momentum. If instead use bare P_b=gamma mv then ratio mc²/Omega, while canonical particle P_p gives (mc²−alpha A²)/Omega. All decompositions stated explicitly.

## 3. What nonlinear frequency selection would have to do

For a general differentiable family of stationary relative equilibria parameterized by its phase Noether action S (positive frequency convention as above), stationarity of E0−Omega S gives dE0/dS=Omega on the family at fixed external parameters and mass. This is the usual energy-charge identity for classical internally rotating solitary waves; e.g. “Effectively flat potential in the Friedberg–Lee–Sirlin model”, Eur. Phys. J. C (2024), DOI 10.1140/epjc/s10052-024-13167-w, publisher indexed relation checked, https://link.springer.com/article/10.1140/epjc/s10052-024-13167-w. This identity follows by differentiating along the branch and cancelling coordinate derivatives by stationarity; no inference of existence of such branch for our HB.

Under Lorentz covariance, zero rest momentum, localized single-frequency rest field, well-defined total four-momentum, phase after boost and E0>0, Omega>0, the coefficient is h_eff=E0/(dE0/dS). Requiring h_eff=h_*>0 constant for EVERY S on an open interval forces
dE0/dS=E0/h_*, E0(S)=C(m) exp(S/h_*).
This is a necessary AND sufficient energy law under those hypotheses; it is not a proposed fitted law or a derivation of h_*. Typical linear bound mode E0=mc²+Omega S does not obey it. If the static field problem is independent of bare mass and E0(m,S)=mc²+F(S) for the same branch, then Omega=F'(S) and at fixed S h_eff changes with m with derivative c²/Omega>0. Nonlinear self-interaction of the field alone (mass-independent rest boundary law and branch) cannot eliminate this difference at the same S. This is conditional, not a general no-go for nonlinear mass-dependent stationary structures or discrete action sectors. In the linear model obtaining one common full ratio by changing S would require S=h_*−mc²/Omega, not dynamically selected, and cannot be positive for arbitrarily large m. Alternatively a genuine internal clock frequency proportional to dressed rest energy across masses with selected action might meet the condition, but imposing that proportionality would be circular. A topological sector or nonlinear stable defect could potentially constrain action; no such mechanism demonstrated. Compact phase alone does not quantize its classical conjugate action.

## 4. Numerical check actually executed

/tmp/klin102/clock.py, saved unchanged in scripts/102/clock.py. NumPy2.3.5 SciPy1.17.0 float64, OPENBLAS_NUM_THREADS=1, deterministic. Normalized c=1,mu=2,alpha=.8,Omega=1.833030277982336. Choose m=.5,1,2,5,10; S=.1,.3,.8; v=.15,.6,−.8 (45 cases), A²=S alpha c²/Omega. All m_dyn>0 (minimum .2206811). For each, use scipy.integrate.quad separately on two half-lines, abs/rel tolerance2e−12, direct derivative formula to integrate field E,P,S,stress. Add actual canonical particle+interaction terms; compare to predicted boosted full quantities. Independently compute smooth equation residual from analytic derivatives, jump coefficient from distribution derivative of moving cusp. Largest absolute discrepancy across those tests 3.552713678800501e−15. This is quadrature/analytic-residual verification of exact family, NOT time integration of coupled nonlinear PDE or experimental wave measurement. No independent numerical stability test or regularization.

At S=.3 all three v values yield (to displayed precision):
|m|P_total/kappa=E_total/omega|cloud-only ratio|
|---:|---:|---:|
|.5|.572772362795|.300000000000|
|1|.845544725590|.300000000000|
|2|1.391089451180|.300000000000|
|5|3.027723627950|.300000000000|
|10|5.755447255900|.300000000000|

At m=2, S=.1,.3,.8 full ratio 1.191089451180,1.391089451180,1.891089451180, respectively. The cloud-only ratio equals the freely set S, not a selected material constant.

Reproduce OPENBLAS_NUM_THREADS=1 python research/scripts/102/clock.py. No seed. Research 101 collective inverse-mass mechanism not yet extended to one mobile particle. The new model yields explicit classical phase transport and demonstrates that even exact simultaneous Planck/de Broglie forms do not suffice to establish a universal quantum scale. Next: seek a physically motivated nonlinear mass-sensitive rest bound-state/clock or a topological action selection with the same microscopic interaction across masses; test E0/Omega rather than imposing it, and distinguish conserved action from quantized action. Need reconnect any successful model to the two actual shift laws and wall-only coupling of HB. Metallic task remains deferred; first manuscript unchanged.
