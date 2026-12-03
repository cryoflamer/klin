# 83. Локальне квантування транспортних вікон

2026-12-03. Продовження 82. PROVEN: moving-frame shear identity (up to common phase) and coherent-state localization trace/upper bound. NUMERICAL: five-step nonlinear local quantum propagation at actual rational-lobe scales, global FFT control, localization spectra of two actual outgoing lobes. OPEN: conditional inside→outside quantum transport, long-time localization crossover, irrational golden cantorus limit and physical lens quantization. Не виведення фундаментальної ℏ.

## 1. Локальна квантова еволюція

Використано ту саму абстрактну карту U з 81 у canonical (P,t), t=arcsin P+Y, [P,t]=iℏ, U=exp(iV_B(P)/ℏ) exp(iV_A(t)/ℏ) Π (even potentials), V_A=k(1−cos t), V_B=2(P arcsin P+sqrt(1−P²)−1). Класичні steps parity, P→P−V_A'(t), t→t+V_B'(P), у підсумку P'=k sin t−P, t'=2 arcsin P'−t.

Нехай classical center (P_c,t_c) та local canonical fluctuation (u,v)=((P−P_c)/sqrt(ℏ),(t−t_c)/sqrt(ℏ)), [u,v]=i. Translation and modulation of the wavefunction by the center give an exact moving-frame factorization, up to scalar phase: parity maps center to its negative and local envelope by u→−u; each shear multiplies by exp(i R_V(x_c,sqrt(ℏ) x)/ℏ) in its own coordinate representation, where R_V(x,d)=V(x+d)−V(x)−d V'(x), x=u or v. The linear part is absorbed in the classical center update; constant only changes global phase. Thus one need not discretize absolute P range with spacing ℏ. For fixed number of steps with bounded local moments, grid spacing in physical P is O(sqrt(ℏ)), and FFT conjugate resolution scales correspondingly. No assertion of bounded resources for arbitrary times or delocalized wavefunctions.

Stable residual for A: k[2 cos(t_c) sin²(d/2)+sin(t_c)(sin d−d)]; small d sin d−d evaluated through d^7 (threshold |d|<.03). For B use exact integral identity R_V(x,d)=d²∫_0^1 (1−s)V''(x+sd) ds, V_B''=2/sqrt(1−P²); evaluate by 8-point Gauss quadrature, check arguments inside chart. Thus actual numerical implementation is not mathematically exact arithmetic or exact quadrature. No truncation to quadratic generator. Norm-preserving unitary FFT on centered local periodic box, norm of ψ normalized in discrete quadrature, tails checked. Initial probe exp(−u²/2) (unsqueezed in canonical P,t), no state optimization. Global phase discarded, so not a direct eigenphase/spectral-flow solver.

## 2. Actual rational transport lobes

Reconstructed barriers from 82, k=1.4975, n=275 (q55,p21) and n=1885 (q377,p144), longdouble vertices and images, Shapely float64 clipping. Chose deterministic anchor pairs minimizing polygon one-way flux over same grid as 82: (0,1), (750,751). At m257 sampled vertices/edge, outgoing polygon E\D with E=G(D), G=F^5, dominant component (other components ~4e−21):
|n|Φ_out at m257|Φ_out at m513|
|---:|---:|---:|
|275|4.494964714715493e−9|4.495211524578032e−9|
|1885|2.087649774104375e−10|2.089395691586756e−10|
m513 agrees with 82 for n275; for n1885 82 m1025 extended Φ≈2.08983480568e−10, excess ~1.24% over action gap remains. Not claim minimal flux or exact irrational barrier. Initial center z=G^-1(c) for c=centroid of largest outgoing lobe; five classical steps land on c to ~3.6e−15. c in (P,Y) approximately (−.90560795,.04419769) and (−.90482678,.05200650). No proof centroid itself is in polygon for arbitrary lobes; here chosen probe is centered near the narrow lobe. Actual lens physical branch not audited.

## 3. Full nonlinear five-step evolution and control

For r=2πℏ/Φ_out=.1,.3,1,3,10, h based on m257 flux, two local grids N4096,L64 and N8192,L96 (u∈[−L,L)). For n1885 ℏ ranges 3.3225978099339e−12 to 3.3225978099339e−10; for n275 7.153958533706219e−11 to 7.153958533706219e−9. Max norm deviations ~2e−15. At N8192 max edge probability (<tail criterion> |u|>.8L or |v|>.8 max|v| at any recorded full step) ~4.77e−7; N4096 up to1.59e−4, not rigorous error bound. At high r, nonlinear covariance correction vs linear monodromy M M^T/2 reaches ~2.91e−5 (n275) or ~1.30e−6 (n1885), checked independently with analytic Jacobian. No approximation of the actual evolution by this covariance.

Independent global comparison: ℏ=1e−6, Nglobal=2500000, same global operator as 81, box=1.25, extension linear beyond |P|=1. Local N8192,L90. Remove final carrier exp(i t_c(P−P_c)/ℏ), interpolate global envelope to local grid via cubic spline, normalize, align common phase. Norm defect n275=3.628220579482884e−9, n1885=3.86709434917821e−9. Global probability outside compared window negligible at floating precision (reported negative ~1e−15 due rounding). This verifies local five-step propagation for these two probes at accessible ℏ, not uniform error estimate for all ℏ/states.

At smaller ℏ, compare final probability on outward side of tangent line to D near c. Normal in (P,t) chosen to point toward c, tangent from arclength secant ±1e−6; distances ~1.69e−7 (n275), ~2.05e−7 (n1885). For normal (a,b), spectral projector of linear quadrature a u+b v+offset>0, evaluate with chirp exp(i a u²/(2b)) and FFT, fractional boundary bin interpolation. Linear-classical control is Gaussian transported by exact monodromy (not exact nonlinear classical ensemble). N8192:
|r|n275 quantum|n275 linear-classical|n1885 quantum|n1885 linear-classical|
|---:|---:|---:|---:|---:|
|.1|.53794244|.53796633|.58751909|.58751557|
|.3|.52191148|.52194199|.55080318|.55080128|
|1|.51197397|.51202237|.52787868|.52787791|
|3|.50686162|.50694182|.51610405|.51610406|
|10|.50365796|.50380233|.50882135|.50882224|
Difference of reported probability between N4096 and 8192 <6e−7; not complete convergence of chirped measurement or phase-space shape. No special change at r=1. Crucially this is a final half-plane observable for an unconditioned Gaussian, not P(exit|initial inside D), not flux, not actual full curved barrier projector. Coherent packet can overlap both sides from the beginning; half-plane probabilities near 1/2 cannot be interpreted as a transport suppression or lack thereof.

## 4. Exact quantum localization constraint

Let L be a measurable transport lobe of finite canonical area Φ_L. In a specified canonical plane with standard normalized Gaussian coherent states |z> and resolution of identity ∫|z><z| dz/(2πℏ)=I, define the anti-Wick (Husimi POVM) effect
$$A_L=\int_L |z\rangle\langle z|\,{dP\,dt\over 2\pi\hbar}.$$
Then 0≤A_L≤I, trace-class and
$$\operatorname{tr}A_L={\Phi_L\over 2\pi\hbar},\qquad
\sup_{\|\psi\|=1}\langle\psi,A_L\psi\rangle
=\|A_L\|\le\min(1,\Phi_L/(2\pi\hbar)).$$
Proof: integrate positive rank-one operators using resolution of identity and trace of a normalized projector =1 (Tonelli); positive operator norm bounded by trace. For threshold a>0 number of eigenvalues ≥a ≤floor(Φ_L/(2πℏ a)). This is exact, not semiclassical. Under a choice of Gaussian frame in another canonical chart, the trace remains area/(2πℏ), but spectrum can depend on that measurement. For nonlinear canonical shear one can transport the resulting POVM back by the exact unitary phase multiplication, not assume that this equals the original Gaussian POVM. Unitarity implies tr(U†A_L U)=tr A_L, but that fact alone says nothing about inside-to-outside conditioned transitions. In particular, a small Husimi localization capacity is NOT a bound on all quantum transport amplitudes through L; tunneling/interference need not pass through a classical lobe.

Analytic disk control: if L is a disk in the chosen coherent chart, write α=(u+iv)/sqrt(2ℏ), radius squared a=Φ_L/(2πℏ). Rotation invariance makes A_L diagonal in Fock basis, λ_n=(1/n!)∫_0^a e^(−s)s^n ds. Maximum λ0=1−exp(−a). At a=1 this is .63212056, not a sharp spectral transition; half probability occurs at ℏ=(Φ_L/2π)/ln2. This is analytic benchmark, not simulated disk transport.

## 5. Spectrum of actual lobe POVMs

At m513 reconstruct outgoing polygon, transform (P,Y)→(P,t), polygon approximation by transformed vertices. Canonical areas 4.495211183444324e−9 and 2.089394048684493e−10 (relative difference vs Φ_out <8e−7). Integrate over largest polygon via constrained Delaunay triangles, tensor-product Gauss quadrature after triangular Duffy transform (order4,8,12), positive weights. Mean-center and det1 affine whitening S of area-weighted covariance. Fock vectors V_n=e^(−|α|²/2)α^n/sqrt(n!) normalized coherent coefficients, accumulate PSD quadrature matrix. Cutoff heuristic N=max(64,ceil(2 max|α|²+30)), skip if N>500; trace checks. No interval-certified quadrature or rigorous error bound. Order4 at r=.1,n275 gave spurious λ>1 (1.0519), rejected; order8 yields .99763 but not higher-order checked, exclude r=.1 from main table. r=.3,1,3,10 where stable order8→12 used (n1885 affine .3 skipped cutoff559). For nonlinear straightening choose weighted least squares polynomial P_b(t) degree3 in centered scaled t; shear P→P−P_b(t), t unchanged, determinant1, then covariance whitening. Degree1 is equivalent to affine whitening up to rotation. Polynomial choice is heuristic, not global physical polarization or optimization over all gauges. Quadrature weights unchanged by shear. Shape ratio sqrt(det covariance)/area changes n275 .14434→.10006, n1885 1.18340→.09509 (disk 1/(4π)=.07958), consistent with long curved lobe being straightened.

r=2πℏ/Φ_out, where Φ_out is m513 area of full outgoing region, largest lobe virtually same area; λmax values from order12:
|r|disk (a=1/r)|n275 affine|n275 cubic shear|n1885 affine|n1885 cubic shear|
|---:|---:|---:|---:|---:|---:|
|.3|.964326|.88969708|.93724420|skipped|.94373113|
|1|.632121|.54089528|.59598189|.26808802|.60404181|
|3|.283469|.25733299|.27410052|.13831461|.27628117|
|10|.095163|.09173751|.09402709|.06256319|.09429883|

At r=1, n275 after shear λ1..3=.59598189,.26225222,.09932655; n1885 .60404181,.26322649,.09544920. Trace for affine and cubic shear respectively ~.9999999241 (n275), .9999992137 (n1885), consistent with quadrature area/(2πℏ). Agreement of trace is expected for coherent-state quadrature and does not alone ensure spectrum accuracy. λmax differences order8→12 at r≥.3 below 1.6e−6 where both evaluated. No sharp transition; strong suppression of maximum lobe Husimi mass at r≫1, and approximate collapse after chosen shape straightening (r=1 λmax differs ~.00806). Affine result at same r strongly differs: flux sets trace but not full localization spectrum. Changing POVM is a real choice, not an invariant improvement of physical transport. The two fluxes differ ~21.5×, but curves of the chosen straightened effects nearly coincide. This is a useful independent manifestation of flux in quantum localization capacity, not proof of universal quantum transport or unique emergent ℏ.

## 6. Reproducibility and next step

Actually executed /tmp/klin83/local.py 275 and 1885, globalcheck.py, shape.py, refine.py 275 and 1885; saved these scripts in research/scripts/83. OPENBLAS_NUM_THREADS=1 python script.py [periods]. NumPy 2.3.5, SciPy 1.17.0, Shapely 2.1.2; deterministic, local FFT complex128, barrier longdouble before clipping. First combined run had transport error, repeated separately with results; initial streaming refine launch unavailable, ordinary calls completed. No random seeds. Rejected underresolved order4 quadrature case and high Fock cutoff cases. No claim to reproduce long-time quantum transport literature by a single wavepacket. Next: construct input/output lobe-adapted coherent POVMs using canonical shear, propagate their optimized Fock superpositions by moving grids with adaptive squeeze/chirp, compute matrix of conditional transmission A_out^(1/2) U A_in^(1/2) for independently specified inside and outside regions. Compare normalized transport vs flux, test other barriers and multi-step interference; need quantum definition of the regions and localization frame, not merely count classical cells. For global long-time dynamics need multi-patch method and phase bookkeeping. No manuscript change; no new priority claim or literature audit.
