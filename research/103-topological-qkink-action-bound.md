# 103. Топологічний Q-кінк та нижня межа фазового масштабу дії

2026-12-03. Continuation of 102. PROVEN within the specified classical easy-axis O(3) sigma model: exact rotating topological kink, constrained energy bound, phase-energy-momentum ratio and its positive minimum on the rotating kink family. VERIFIED: 72 combinations of clock parameter, internal rotation and boost by direct quadrature and field-equation residual; 15 fixed-charge width controls. OPEN: dynamical selection of the minimizing ratio, realization in HB, normalization and universality. No quantum constant derived.

## 1. Classical model and known background

Let n=(sin theta cos phi,sin theta sin phi,cos theta) be a unit vector on the spatial line. Use a positive inertia density rho (dimensions energy*time^2/length), speed c>0, easy-axis clock parameter Omega0>0 (inverse time). Lagrangian density
L=rho/2 [theta_t^2+sin^2(theta) phi_t^2-c^2(theta_x^2+sin^2(theta) phi_x^2)-Omega0^2 sin^2(theta)].
This is an auxiliary classical field, not derived from the mechanical HB boundary. The two vacua n_z=+1,-1 give the kink sector N=(cos theta(-infinity)-cos theta(+infinity))/2=1; the opposite sector is N=-1, same-vacuum sector N=0. In this model N is an endpoint invariant, not an arbitrary integer winding on the sphere. No assertion of stable arbitrary-N multikinks. Rotation phi -> phi+constant gives the independent signed Noether action S=-rho integral sin^2(theta) phi_t dx (positive for negative phase rotation). Compact phase does not imply discrete S.

Known Q-kinks: E. Abraham and P. K. Townsend, Q-kinks, Phys. Lett. B 291 (1992) 85–88, DOI 10.1016/0370-2693(92)90122-K (publisher abstract and bibliographic record checked); More on Q-kinks: a (1+1)-dimensional analogue of dyons, DOI 10.1016/0370-2693(92)91558-Q (publisher abstract checked). M. Eto, J-kink domain walls and the DBI action, JHEP 06 (2015) 160, arXiv:1504.00753, https://arxiv.org/abs/1504.00753, https://arxiv.org/pdf/1504.00753, page 3, equations (2.6)–(2.11) inspected visually. Its massive CP1 domain-wall energy and Noether charge give the same one-dimensional profile and square-root bound in the corresponding units, there per transverse area. No novelty claim for Q-kink profile, Lorentz boost, or energy-charge law. Here analyze the specific ratio E/Omega as the criterion from Research102.

## 2. Exact solution and constrained energy bound

For 0<Omega<Omega0 set lambda=sqrt(Omega0^2-Omega^2)/c. At rest choose
theta(x)=2 arctan exp(lambda(x-X)), phi=-Omega t+phi0.
Then theta_x=lambda sin theta, theta_t=phi_x=0, phi_t=-Omega. Direct substitution gives both Euler–Lagrange equations: theta_tt-c^2 theta_xx - sin theta cos theta (phi_t^2-c^2 phi_x^2-Omega0^2)=0 and partial_t(sin^2 theta phi_t)-c^2 partial_x(sin^2 theta phi_x)=0.

Define J_T=2 rho c>0, a dimensional action supplied by the coefficients of the classical field, so rho c integral sin theta theta_x dx=J_T N. For all regular finite-energy fields in N=1 with the given endpoints (angles interpreted locally on the sphere), the energy square completion at trial 0<=Omega<Omega0 is
E-Omega S=J_T sqrt(Omega0^2-Omega^2)
+rho/2 integral [theta_t^2+c^2(theta_x-lambda sin theta)^2+sin^2(theta)((phi_t+Omega)^2+c^2 phi_x^2)] dx.
The boundary term is 2 rho c^2 lambda. For S>=0 optimize the lower bound over Omega; for negative S reverse phase sign. This proves E>=Omega0 sqrt(J_T^2+S^2). The given kink saturates at its charge. No need to assume a fixed width or prescribed ansatz for the bound; the field coordinates can be expressed with n at the poles. Equality yields rotating kink up to position and phase. This is a constrained global energy minimum at fixed S,N, not a claim of asymptotic attraction or a separate dynamical orbital-stability proof.

Direct integration uses integral sech^2(lambda x)dx=2/lambda:
S=J_T Omega/sqrt(Omega0^2-Omega^2), E0=J_T Omega0^2/sqrt(Omega0^2-Omega^2)=Omega0 sqrt(J_T^2+S^2).
Thus dE0/dS=Omega, in agreement with Research102. The bare static kink mass is M_static=J_T Omega0/c^2. Rotating kink mass is E0/c^2. S spans all positive reals within the SAME topological sector, and static S=0 exists. The Noether action has no positive lower bound merely from topology.

## 3. Boost and positive bound on the phase scale

Boost with |v|<c, gamma=(1-v^2/c^2)^(-1/2), replace x-X by gamma(x-vt-X_lab) in profile and phase by kappa x-omega t+phi0, omega=gamma Omega, kappa=gamma Omega v/c^2. The field Lagrangian is Lorentz covariant, rest total momentum zero, and rest stress vanishes pointwise. Direct integration of energy and momentum gives E=gamma E0, P=gamma E0 v/c^2; S invariant. For v != 0 and Omega>0:
h_phase=P/kappa=E/omega=E0/Omega=S+J_T^2/S.
This is the full soliton energy, not bare particle subtraction. At v=0 use E/omega only. At Omega=0 there is no internal phase clock and the ratio is undefined (diverges when approached from positive Omega). The negative phase convention gives positive S; for opposite rotation use absolute phase rates/charge to discuss positive scale.

AM-GM, or exact identity h_phase-2J_T=(S-J_T)^2/S, yields a unique minimum along the positive-charge kink branch:
S_*=J_T, Omega_*=Omega0/sqrt(2), E0_*=sqrt(2) J_T Omega0,
h_min=2J_T=4 rho c.
Equivalently with r=Omega/Omega0 in (0,1), h_phase=J_T/[r sqrt(1-r^2)]. At minimum the time-rotation and spatial-gradient contributions to E0 are equal (each rho Omega^2/lambda and rho c^2 lambda respectively), because Omega=c lambda. Total potential energy equals their sum. This is a possible diagnostic balance, NOT a derived dynamical selection law. The stationary ratio has quadratic variation in S-J_T; for h_phase/(2J_T), excess is (S/J_T-1)^2/[2(S/J_T)]. The mass scale changes with Omega0, but h_min is unchanged if rho and c are fixed. This means different model parameters (different easy-axis clocks) rather than different particles in one fixed physical HB. It is independent of boost and Omega0, NOT independent of rho or c. Multiplying the whole classical Lagrangian by a positive constant preserves all field solutions but multiplies E,P,S,J_T,h_min by that constant. Topology alone cannot determine the dimensionful normalization. No identification with physical hbar.

The positive minimum pertains to the ratio of energy to internal phase frequency on the exact rotating family, NOT a smallest canonical action, minimal phase area or a general lower bound for all time-dependent topological fields. Minimizing E at fixed N with S free selects S=0, not S=J_T. In an isolated U(1) invariant system S is conserved; all other S sectors cannot relax to the ratio minimum unless charge transfers to other degrees of freedom. Adding such an exchange plus a dynamical principle favoring h_phase rather than E would be a new physical assumption. The branch E0(S) is not exponential as required in 102 for a constant E0/Omega on an open S interval. This is a candidate extremal action scale and a negative control against interpreting topology alone as quantization.

## 4. Actual numerical verification

Executed /tmp/klin103/qkink.py, saved unchanged as research/scripts/103/qkink.py. NumPy 2.3.5, SciPy 1.17.0; float64, deterministic, normalized rho=.37,c=1.4,J_T=1.036,h_min=2.072. Four clock parameters Omega0=.4,1,2.5,5; six internal rotation fractions r=.1,.3,.5,1/sqrt(2),.85,.95; three velocities v/c=-.8,0,.6. Total 72 cases. Independently integrate explicit local energy, momentum, Noether and topological densities with scipy.integrate.quad over z=lambda gamma(x-vt), absolute and relative tolerance 2e-12; check smooth field equations at 201 points z in [-8,8]. Compare with formulas above; max absolute discrepancy across normalized quantities 7.105427357601002e-15. This verifies exact family algebra and numerical integration, not time integration or independent experimental validation.

Numerical bounded minimization of integrated E/omega with r in [.05,.99], xatol1e-12:
|Omega0|M_static (J_T Omega0/c^2)|r at minimum|h_min|
|---:|---:|---:|---:|
|.4|.211428571428571|.7071067792668967|2.071999999999999|
|1|.528571428571429|.7071067897590793|2.072|
|2.5|1.321428571428571|.7071067792701751|2.0719999999999996|
|5|2.642857142857143|.7071067792701751|2.0719999999999996|
At Omega0=1:
|r|S|E0|h_phase|
|---:|---:|---:|---:|
|.1|.10412191766085435|1.0412191766085437|10.412191766085437|
|.3|.3258069272531722|1.086023090843907|3.620076969479691|
|.5|.5981348788804522|1.1962697577609047|2.3925395155218094|
|.7071067811865475|1.0359999999999998|1.4651252506185262|2.0719999999999996|
|.85|1.6716570621193008|1.9666553671991773|2.3137121967049143|
|.95|3.151962579499334|3.3178553468414043|3.4924793124646363|

Fixed-S width check at Omega0=2.5: for S/J_T=.2,1,3 use arbitrary inverse width b=q b_opt where q=.5,.8,1,1.2,2; choose phase rate S b/(2rho) to preserve charge. Energy E(b)=rho(c^2 b+Omega0^2/b)+S^2 b/(4rho). This is analytic evaluation of restricted shape variation (15 cases), not PDE evolution; exact minimum at b_opt=Omega0/[c sqrt(1+(S/J_T)^2)]. At S/J_T=1 the excess energies for q=.5,.8,1,1.2,2 are .9157032816365787,.09157032816365751,-4.44e-16,.06104688544243775,.9157032816365787 respectively. All nonoptimal widths tested give positive excess. Every fixed S tested has its own energy minimum, not just S=J_T.

Reproduce OPENBLAS_NUM_THREADS=1 python research/scripts/103/qkink.py. No random seed. No time evolution, material implementation, or quantum spectrum. No modifications to the manuscript. Next: a genuine mechanism tying Noether action to topological charge (rather than simply optimizing an unphysical ratio), or independent physical phase response with action scale fixed by constitutive coefficients. In particular investigate first-order geometric phase terms in classical magnetic texture dynamics: distinguish topological symplectic flux with externally supplied action density from a selected internal Noether action. Do not assume that integrality of topological degree quantizes canonical action; do not identify h_min with hbar. Metallic research remains deferred.
