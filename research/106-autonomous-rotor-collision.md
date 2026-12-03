# 106. Автономний граничний шар із внутрішнім ротатором

2026-12-03. Продовження 34,96,105. PROVEN: exact scattering from an engineered stationary momentum-dependent harmonic wall layer; reciprocity of shift and rotor phase; simultaneous local realization of both HB shift profiles and the optical action cocycle at one compatible sector; no dynamical selection of rotor action in this model. VERIFIED: 540 isolated collisions at two tolerances, seven sector controls, 592 two-collision returns including oscillator controls. OPEN: ordinary material realization of layer and feedback selecting rotor action. No fundamental Planck constant or quantum spectrum derived.

## 1. Stationary collision Hamiltonian

Use boundary arclength s, inward-to-layer normal coordinate n>=0 (the layer is outside the free billiard interior), momenta P,p_n, rotor angle theta mod 2pi and its canonical momentum J. Translational mass m>0, rotor moment of inertia I>0. On a product-metric collar choose
H=p_n²/(2m)+P²/(2m)+J²/(2I)+m nu(P,J)² n²/2.
This is an engineered momentum-dependent interaction, not a conventional position-only wall potential. At the interface n=0 it matches the free kinetic energy and the free rotor energy. A curved collar uses the product metric rather than the Euclidean curved metric outside the arc; it is an ideal piecewise Hamiltonian model, not a smooth Euclidean material. Glue to free Euclidean billiard flight by matching s,P,n=0 and reversing the sign of the normal velocity after the layer return. Local regular collisions away from endpoints and grazing only; the layer must extend sufficiently far to contain the excursion. No thin-layer limit or actual passive material construction asserted. The layer can be stationary because no explicit time or external switching enters H. P,J are conserved in each layer, J also in free flight. The positive frequency nu is fixed as a function of P,J before the experiment, with a positive local domain specified below.

At fixed total energy E and N=E-P²/(2m)-J²/(2I)>0, the normal oscillator starts at n=0 with p_n=+sqrt(2mN), returns at tau=pi/nu with p_n reversed. Its normal abbreviated action (integral p_n dn along that excursion) is W=pi N/nu. Direct integration of Hamilton equations uses integral n² dt=N tau/(m nu²). Consequently
Delta s = P tau/m + (N tau/nu) nu_P = -W_P|E,
Delta theta = J tau/I + (N tau/nu) nu_J = -W_J|E,
tau=W_E|P,J (nu independent of the actual energy).
These identities are exact and include the ordinary drift during the collision; no subtraction of free rotor rotation is needed. They agree with Hamilton-Jacobi generating-function theory; background D. Cline, Variational Principles in Classical Mechanics, section 15.4, https://phys.libretexts.org/Bookshelves/Classical_Mechanics/Variational_Principles_in_Classical_Mechanics_%28Cline%29/15%3A_Advanced_Hamiltonian_Mechanics/15.04%3A_Hamilton-Jacobi_Theory (indexed generating-function explanation checked). Known pensive billiard shifts/variational principles: Drivas, Glukhovskiy, Khesin, Pensive Billiards, Point Vortices, and the Silver Ratio, Forum of Mathematics Sigma 13 (2025), e171, DOI 10.1017/fms.2025.10119, https://www.cambridge.org/core/journals/forum-of-mathematics-sigma/article/pensive-billiards-point-vortices-and-the-silver-ratio/760C9A9533AF05E8FCE0F8DDCCD27A37 (publisher page and indexed abstract checked). No novelty claim for HJ identities or pensive billiards.

At fixed E, smooth W implies the reciprocity condition partial_J Delta s = partial_P Delta theta. In this cyclic-coordinate class, a shift independent of J on an open momentum domain necessarily has phase independent of P. Thus a nonconstant required phase cannot be produced with an exactly J-independent shift on that domain. This does not rule out more general interactions with angle-dependent J exchange, energy changes, or additional variables; it concerns the actual full phase at fixed E, not phase after an arbitrary subtraction.

## 2. Inverse construction at a design energy

Fix once and for all a positive design energy E_* and mechanical parameters m,I. Put P0=sqrt(m E_*), J0=sqrt(I E_*), L=J0/P0=sqrt(I/m), where L is a length. Do not confuse P0 with the actual translational momentum magnitude at other J. For each side use its prescribed shift function ell(u) in length units from 34, where u is dimensionless, and its primitive H_ell(u)=integral_0^u ell(v)dv. Define g(u)=H_ell(u)/L. Choose a dimensionless constant C>0 large enough on the desired compact chart that C-g(u)>0. Set
u=P J/(P0 J0),
W_*(P,J)=(J0²/J)[C-g(u)],
N_*(P,J)=E_*-P²/(2m)-J²/(2I),
nu(P,J)=pi N_*/W_*.
This is an inverse design, not a naturally derived constitutive law. Restrict J>0, N_*>0, C-g>0, u in regular branch. Can extend nu positively outside a compact subset of this domain, but no global chart or all-energy equivalence claimed. E_* is a fixed parameter in the Hamiltonian, not the instantaneous energy inserted into its equation of motion. Actual W(E,P,J)=pi N(E,P,J)/nu, hence equals W_* only on E=E_*.

By explicit differentiation at E=E_*,
Delta s=ell(u),
Delta theta=(J0²/J²)[C-g(u)+u ell(u)/L].
At J=J0, actual translational magnitude is P0 and u=P/P0, so
Delta s=ell(P/P0), Delta theta=C+[P ell(u)-P0 H_ell(u)]/J0.
The bracket is exactly the physical shift action primitive of Research96. The free rotor rotates at J0/I=P0²/(m J0); a free flight of Euclidean length d therefore adds P0 d/J0 to theta. Using the two sides of 34 (ell_f(u)=R A(-asin u)/sqrt(1-u²), ell_a(u)=R[B(-u)+2asin u]), the return map at J0 is exactly p'=A(q)-p, q'=B(p')-q. Here p,q are the normalized ray coordinates of 34, not P. The full rotor phase, unwrapped, is
Delta theta_return = C_f+C_a + (P0 R/J0)[2+sqrt(1-p²)-sqrt(1-p'²)+V_A(q)+V_B(p')-p'B(p')],
with V_A'=A, V_B'=B, both zero at zero. This follows by adding the *actual* rotor rotation in the layers and free flight; no independent optical phase is assigned to the particle. The expression equals the ideal phase action of 96 divided by J0, plus one common constant per return. This is not necessarily the full abbreviated action of the enlarged mechanical system, which includes the rotor and normal excursion. The physical HB map is reproduced at collision endpoints; actual collision durations are positive and generally depend on P,J. No assertion of equality of original instantaneous-collision time parametrization.

## 3. Compatibility, equipartition, and limitations

At E=E_* and variable J>0 let P_tr(J)=sqrt(2m(E_*-J²/(2I))) be the true free momentum magnitude. Then u=(P/P_tr) b(J), b(J)=P_tr J/(P0 J0). Writing z=J/J0, b=z sqrt(2-z²), 0<z<sqrt(2), and b²=1-(z²-1)². Thus b<=1 with equality iff J=J0. For flat profiles with ell_f'(0)≠0 (including A=k f, k f'(0)≠0), agreement with the entire desired normalized profile on an interval about normal incidence forces b=1 by differentiation at zero. Independently free rotor phase per unit path length is (J/I)m/P_tr, whereas the target is P_tr/J. These agree iff J²/I=P_tr²/m, again J=J0 at fixed E_*. Equivalently translational and rotational kinetic energies are equal. This is a compatibility condition for the designed model; the construction explicitly uses E_*, J0, P0 and the inverse profile. It is not an independent prediction that ordinary matter or HB selects equipartition. J is an exact constant of motion even at every collision, so other sectors cannot converge to J0; the set of compatible states has codimension one on the energy shell. No locking basin or stochastic thermalization implied. With a different phase law the same map at J0 can be retained: change W_* by (J-J0)F(P), with F smooth and positive W retained locally, leaving W_P at J0 unchanged while changing Delta theta by -F(P). The phase lift is not determined by the reduced map.

At the compatible sector the coefficient J0=sqrt(I E_*) has units action; also in free flight omega_rot=J0/I and E_*/omega_rot=J0. It is a classical action ratio. The ordinary rotor admits continuous J. Across design energies at fixed I this candidate scales as sqrt(E_*), and it depends on I; there is no universal constant. Changing particle mass without changing the wall law has not been shown to preserve the target map: nu explicitly depends on m and I. The design works at E_*, not automatically at other energies in the same device. A genuinely autonomous angle-dependent interaction might exchange J, but Hamiltonian volume preservation rules out asymptotic attraction to a lower-dimensional invariant sector from a finite-volume open basin in a closed finite-dimensional conservative system. No such exchange/selection model is proposed here.

## 4. Actual numerical controls

Executed /tmp/klin106/rotor.py and saved identical source as scripts/106/rotor.py. NumPy 2.3.5 SciPy 1.17.0, float64, deterministic, OPENBLAS_NUM_THREADS=1. Normalized m=1.7,I=.8,E_*=1.3,R=1,C_f=C_a=1, P0=1.4866068747318506,J0=1.019803902718557,L=.6859943405700354. Integrate Hamilton equations for (n,p_n,s,theta) with conserved P,J, analytic derivatives of nu; DOP853 rtol 1e-9 or 1e-12, atol=.05 rtol, terminal downward n=0 event, integration limit 1.1 pi/nu. Compare to predicted shift, phase, normal reversal, duration, energy at all output nodes. 3 functions id,sin,quad=x+x²/2; k=.6,1,1.6; both sides; J/J0=.7,1,1.2; normalized incidence -.18,-.08,0,.08,.18. 270 collisions each tolerance:
|rtol|max shift error|max phase error|max normal momentum error|max time error|max energy error|
|---:|---:|---:|---:|---:|---:|
|1e-9|6.27031205e-11|2.36821451e-10|6.57563559e-10|9.10613807e-11|5.94546190e-10|
|1e-12|8.71525074e-14|2.15161222e-13|1.98463468e-12|1.05915277e-13|2.13273843e-12|
The derivatives use analytic shift primitives rather than numerical differencing; the actual collision evolution integrates the differential equations, not target map iteration.

Sector control at normalized incidence .18, id,k=1,flat, fixed layer parameters:
|J/J0|b|actual shift/target|free phase per length/target|
|---:|---:|---:|---:|
|.5|.6614378278|.6532732585|.1428571429|
|.7|.8601744009|.8552253752|.3245033113|
|.9|.9817840903|.9809953976|.6806722689|
|1|1|.999999999999864|1|
|1.1|.9777013859|.9767421253|1.5316455696|
|1.2|.8979977728|.8941452870|2.5714285714|
|1.35|.5687651097|.5603467780|10.2676056338|

Full local semicircle trace at J0: independent Cartesian ray intersections/reflections, integrate both wall collisions numerically, shift endpoints by actual s and rotate velocity on the arc, add actual rotor angles and free elapsed time times J0/I. Compare to target recurrence evaluated at actual incoming p,q, and cumulative predicted phase along that trajectory. 3 functions, 3 k values, 8 initial phases on radius .025 circle in (p,q), 8 returns each, 576 returns (1152 collisions), fine tolerance. Max local map component error 7.65915109e-14, max accumulated phase discrepancy 3.27560201e-12. All tested endpoints and outgoing directions stay on regular alternating branch, no grazing claims for other initial data. Four additional exact oscillator cycles k=1, p=q=r with r=0,.02,.1,.2, 4 returns each (32 collisions). Expected unwrapped rotor phase 8C+8P0 R/J0=19.661903789690598; measured 19.661903789692076,19.661903789692133,19.661903789691728,19.661903789691454, respectively. Largest phase discrepancy 1.535e-12. This is a layer scattering + ray trace calculation, not full Cartesian smooth material dynamics, not experimental data, not a quantum simulation. Total 1731 numerical collision integrations across all tests. No seed. Reproduce OPENBLAS_NUM_THREADS=1 python research/scripts/106/rotor.py.

## 5. Conclusion and next direction

We now have a concrete stationary autonomous extended Hamiltonian realizing both shifts and their full phase at a compatible energy/rotor sector. It closes the construction gap in 105 at the level of an ideal engineered collar, but the action selection is still absent. In particular a cyclic rotor preserves the very continuous degree of freedom we hoped would be selected. This is a suitable checkpoint: do not endlessly add auxiliary systems or interpret the designed J0 as derived hbar. A future separate project could investigate a physical phase-bearing collision mechanism with exchange and an independently fixed constitutive action. Return to the deferred metallic hierarchy (94, README: m=4..10 and analytical scaling) or to the original HB spectral universality question; the choice should be coordinated with the author. First manuscript unchanged.
