# 85. Адаптивна метаплектична еволюція транспортних станів

2026-12-03. Продовження 84. PROVEN: decomposition of centered phase multiplication and Fourier transform into a moving dilation/chirp and a bounded fractional rotation (up to common scalar phase). NUMERICAL: reproduction of n275 transmission and resolved n1885 transmission. OPEN: independent inside/outside transport, long-time dynamics, irrational limit, physical quantization. No fundamental Planck constant derived.

## 1. Moving dilation and chirp

In either coordinate representation (u or v of 83), write the centered wavefunction as
$$\psi(s)=l^{-1/2}e^{ics^2/2}w(s/l),\quad l>0.$$
The same frame (l,c) is shared by all basis vectors. This is an exact unitary dilation and quadratic phase, independent of the state. For a shear exp(i R_V(s_c,sqrt(h)s)/h) absorb its quadratic part by c→c+V''(s_c), multiply w(q) by exp(i r_V(sqrt(h)l q)/h), where
$$r_V(d)=V(s_c+d)-V(s_c)-d V'(s_c)-d^2 V''(s_c)/2.$$
No quadratic truncation of the actual phase. For V_A use trigonometric residuals with Taylor evaluation for |d|<.03 (odd through order7, even through order8). For V_B use
$$r_V(d)=\frac{d^3}{2}\int_0^1(1-s)^2 V'''(s_c+sd)\,ds,\quad V_B'''(P)=2P/(1-P^2)^{3/2}.$$
16-point Gauss quadrature, check |P|<1 throughout grid. Exact integral identity, approximate numerical evaluation.

For forward Fourier transform exp(−i s s')/sqrt(2π), take
$$l'=\sqrt{l^{-2}+c^2l^2},\quad c'=-cl^2/(l')^2,\quad \theta=\operatorname{atan2}(1,cl^2).$$
Substituting s=lq, s'=l'q' and removing output chirp gives kernel proportional to exp(i[(q²+q'²)cos θ−2qq']/(2sin θ)), since l l'=1/sin θ and cl²=cot θ. This is the fractional Fourier rotation, up to common phase. Its metaplectic operator is a product of three bounded shear multipliers: K D K, K=exp(−i tan(θ/2) q²/2), D=exp(−i sin θ p²/2). For θ>π/2 use parity and θ−π, keeping |tan(θ/2)|≤1 in the reduced angle. For inverse Fourier transform append parity. Changes of polarization v→u use inverse Fourier, u→v forward Fourier, with v-representation conjugate momentum −u. Parity of the map acts on centered envelope and center. Track l,c through each of ten shear factors. No discarded nonlinear term except numerical residual evaluation; no claim of rigorous grid error bound. Common scalar phases omitted, so suitable for a single transfer matrix's singular values, not for interference between separately propagated patches or spectral phases. This is standard metaplectic algebra specialized to the map, not a general novelty claim.

Initialize adapted Fock vectors of 84 in v representation, absorb linear coefficient b1 of the fitted polynomial in c=−b1, retain remaining nonlinear phase exactly. At end evaluate output adapted basis on the final v grid with relative chirp and scale, take overlap, form T as in 84. Same effects and classical input/output windows as 84. Monitor Gram errors and tails in normalized coordinate and Fourier grids at initialization, after phase multiplications and after complete fractional rotations; internal rotation shears not separately monitored. Full grid evolution unitary but aliasing possible; convergence tests essential.

## 2. Numerical verification and resolution

Actual local script /tmp/klin85/adaptive.py, NumPy 2.3.5, SciPy 1.17.0, Shapely 2.1.2, complex128, deterministic. Dependencies previous scripts 83,84. Saved source in scripts/85/adaptive.py with repository-relative import path. Commands OPENBLAS_NUM_THREADS=1 python research/scripts/85/adaptive.py n N L nf order [ratios]. L is normalized half-width, not physical P. Fock eigenvalues retained >1e−10. Barrier m513, k=1.4975. No manuscript change.

n275, N8192 L32 nf40 order8: reproduce Research 84 N131072 L256 across all four ratios. p_mix=.6340880408982557,.42785121736364345,.2273367542664663,.08074553554502313. s1²=.87137821,.34918863,.0733400426,.00805353387. Max Gram ~1.4e−15; max recorded propagation tail 2.32e−6 at r10; output tail 1.15e−6. At r=1 sum .427851217322659 (previous 84 .4278512173); recorded tails ~1e−29. 16× fewer grid points for this benchmark, not measured speedup. For n1885, prior fixed grid 524288 did not resolve basis and timed out. Adaptive N8192 L32 gave Gram near roundoff but tails ~.14–.19; rejected. N32768 L32 nf40 order8 at r=.3,1,3,10: p_mix .6597493519741839,.4473801733901904,.2345567673116963,.08117720780228549; max tails respectively 3.92e−18,7.80e−11,9.08e−6,.003474. Last case insufficient as full mode resolution, despite converged weighted sum.

n1885 N65536 L32 nf48 order12 (all four ratios), max Gram 1.8e−15, max propagation tails 3.62e−27,3.49e−26,1.68e−13,1.31e−6, respectively. Last case separately repeated N131072 L40 nf48 order12: max propagation tail 4.91e−9, output tail 3.29e−16. p_mix=.08117720779975725, vs .08117720779975708 at N65536. No rigorous error certificate. For r=.3,1,3, change in p_mix between 32768 and 65536 (also change in quadrature and Fock cutoff) <1.82e−9; r10 change ~2.53e−12, though first grid had substantial tail. At r=.3 individual smaller channels converge more slowly (~3.2e−5 change in third s²). Use fewer significant digits than raw output.

## 3. Two-barrier comparison

Phi275=4.495211524578032e−9, Phi1885=2.089395691586756e−10 (ratio 21.51), r=2πh/Phi. n1885 is a rational barrier of chosen geometry, with flux ~1.2% larger than action gap; not proven minimal or irrational cantorus flux. Table (n1885 high-resolution):
|r|s1²|s2²|s3²|p_mix|sum s²|best alignment sum|
|---:|---:|---:|---:|---:|---:|---:|
|.3|.89579103|.65097594|.37892615|.659749350158|2.199164500449|2.200173462611|
|1|.36900883|.06908528|.00856334|.447380173340|.447380173310|.448242423680|
|3|.0759899434|.00216188199|.0000335102569|.234556767310|.078185589097|.079278517218|
|10|.00810042193|.0000172837368|.0000000151081478|.081177207800|.008117720775|.008943680312|

At r=1 h≈3.3254e−11. At r=.3 h≈9.976e−12. Compared with n275 p_mix at equal r, absolute differences .0256613,.0195290,.0072200,.00043167. Approximate collapse, not universality, especially because frames fit matched lobes independently and geometry determines preparation/measurement. No distinct transition at r=1. For r=1 n1885 sum/best alignment≈.99808, n275≈.99544. Much of observed behavior attributable to matched geometry and localization, not independently established dynamical suppression. At r≫1 expected leading rank-one behavior from finite window POVM: if coherent states approach the respective centers at increasing h in a fixed physical frame, A_i≈a_i |0_i><0_i| and A_o analogously; p_mix≈a_o |<0_o|U_G|0_i>|², conditional on this asymptotic and overlap. Not an established asymptotic of full nonlinear physical map. Future tests with independently chosen regions and wrong-window controls remain necessary. No literature priority assertion; no new bibliographic audit.

## 4. Intermediate rational barriers at r=1

Additional actual runs n445 and n1165, same k and lobe construction, independent grid/quadrature/cutoff controls. 
|n|Phi|s1²|s2²|s3²|p_mix|
|---:|---:|---:|---:|---:|---:|
|445|1.2500516758640683e−9|.37717341|.06922158|.00787104|.45484360468688734|
|1165|2.733110657910989e−10|.37716094|.06914734|.00786791|.45475455248221947|
For both initially N32768 L32 nf40 order8, then N65536 L32 nf48 order12. n1165 p_mix change 8.35e−12, max tails ~1e−30. n445 L32 tail .0027, due to a narrow intermediate dilation l≈.09285; despite weighted sum convergence, rejected as insufficient resolution. Enlarged N65536 L64 nf48 order12 gives propagation tail 7.84e−9, then N131072 L96 nf48 order12 gives 1.29e−14, p_mix change <1e−15 at double precision. Across these controls Gram error <1.6e−15. These results establish four-barrier comparison at r=1: .42785122,.45484360,.45475455,.44738017, max spread .0270 (2.70 percentage points). It is not monotone with period; n445 and n1165 agreement is particularly close (8.91e−5 absolute). No claim of convergence to a unique irrational transport curve. Shapes and adapted POVMs differ; these are matched-window transmission experiments and not whole-barrier quantum flux. No independently chosen outside-region test yet.
