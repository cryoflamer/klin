# 100. Механічне походження оберненої масової залежності дисперсії

2026-12-03. Continuation of 97–99. PROVEN within linear classical pendulum/spring chain and conditional co-motion: inverse boundary-mass dependence of long-wave envelope dispersion, resulting action scale, finite-wavelength inequivalence of momentum and energy ratios, fixed-band obstruction to universality across test masses. VERIFIED: independent real dynamical-matrix eigenspectrum, Fourier packet propagation. OPEN: reciprocal coupling to actual HB boundary, particle-dependent band in one fixed physical device, universal physical action. No quantum constant introduced or derived.

## 1. Mechanical origin

Take identical pendula with small transverse displacement y_j, bob mass m_b>0, pendulum length L, gravitational acceleration g>0, lattice spacing a, and linear nearest-neighbor spring stiffness C>0 (force/length). The small-amplitude Hamiltonian is
H_b=Σ [p_j²/(2m_b)+m_b Ω0² y_j²/2+C(y_(j+1)−y_j)²/2], Ω0²=g/L.
This is a specific ideal mechanical boundary model, not a physical installation in HB. Gravitational clock Ω0 is independent of m_b. Use a periodic chain for numerical tests. The exact equations within the harmonic approximation are
m_b ÿ_j=−m_b Ω0² y_j+C(y_(j+1)−2y_j+y_(j−1)).
Plane-wave substitution gives positive branch
ω_b(κ)=sqrt[Ω0²+(4C/m_b) sin²(κa/2)].
Classical result, see Howard Georgi, The Physics of Waves, sections 5.2 and 8.6, https://phys.libretexts.org/Bookshelves/Waves_and_Acoustics/The_Physics_of_Waves_%28Goergi%29/05%3A_Waves/5.02%3A_New_Page and https://phys.libretexts.org/Bookshelves/Waves_and_Acoustics/The_Physics_of_Waves_%28Goergi%29/08%3A_Traveling_Waves/8.06%3A_High_and_Low_Frequency_Cut-Offs (indexed equations and explanation checked). Classical pendulum envelopes in Schrödinger-like form also studied in “Classical analogue to driven quantum bits based on macroscopic pendula”, https://pmc.ncbi.nlm.nih.gov/articles/PMC10603110/ (indexed abstract and summary checked). No novelty claim for chain dispersion or wave-equation analogue.

Remove the common oscillation Ω0, define Δω=ω_b−Ω0. Set x=κa, β=C/(m_b Ω0²). Taylor at κ=0:
Δω/Ω0 = β x²/2 −(β/24+β²/8)x⁴+O(x⁶), at fixed β.
Hence D=Ca²/(2m_b Ω0), with dimensions length²/time, exactly the quadratic coefficient. Long wavelength and small relative bandwidth require |x|≪1 and βx²≪1. For a positive-frequency complex envelope on the chain, the exact free evolution is the spectral multiplier exp(−itΔω(κ)); continuum approximation i∂t w=−D∂ss w is valid at leading order, not an exact rewriting of the entire chain as the PDE of 99. Real pendulum displacement is reconstructed from the positive-frequency signal with velocity set consistently. Classical mode action remains continuous with amplitude. No assumption of quantization.

## 2. Conditional action scale and limits

Let m denote a separate test-particle mass. Do not silently equate m and m_b. If a reciprocal interaction could lock its mean velocity to the narrow-band packet group velocity v_g=dω_b/dκ, then P=m v_g and E_kin=P²/(2m). This lock is a hypothesis here: 99 proved exact co-motion for a continuum quadratic field with a specified moving potential, not for this chain. The present test propagates the free chain packet and calculates the conditional mechanical ratios, not a coupled particle trajectory.

As κ→0 (nonzero), both ratios P/κ and E_kin/Δω tend to
h_eff=2mD=(m/m_b) C a²/Ω0.
If m=m_b for a family of chains where C,a,Ω0 are held fixed, the common limit is h0=C a²/Ω0, independent of the varied common mass. This is not a definition of D in terms of a target h: D follows from Newton equations. It gives a constructively generated mechanical action scale, but h0 still depends on stiffness, geometry and clock. Changing a by factor two at fixed C,Ω0 multiplies it by four. C a² is an energy scale, not an actual excitation energy in every state. In different chains with equal particle and bob mass the equality is a design choice. In ONE fixed chain, changing only particle mass changes h_eff in direct proportion. In particular no universal Planck constant or state quantization follows.

Exact finite-κ ratios for a monochromatic narrow-band ideal lock, 0<|x|<π:
R_P=(P/κ)/h0=(m/m_b) (sin x/x) Ω0/ω_b;
R_E=(E_kin/Δω)/h0=(m/m_b) cos²(x/2) Ω0(ω_b+Ω0)/(2ω_b²).
Thus R_E/R_P=(x/2) cot(x/2) (ω_b+Ω0)/(2ω_b) <1 strictly for 0<|x|<π, since both positive factors <1. Even this classical model does not exactly satisfy both quantum-like ratios at finite wavelength. Expansions at fixed β:
R_P=(m/m_b)[1−(1/6+β/2)x²+O(x⁴)],
R_E=(m/m_b)[1−(1/4+3β/4)x²+O(x⁴)].
The difference is not numerical error. At κ=0 individual quotients are undefined but have the above common limit; at Brillouin-zone edge group velocity vanishes and P/κ=E_kin/Δω=0, not a nonzero action constant.

More generally for a fixed differentiable branch ω(κ) and exact group co-motion, a nonzero constant P/κ=h requires ω'(κ)=h κ/m on the relevant nonzero interval, so Δω=h κ²/(2m) with rest value chosen consistently. Alternatively requiring equality of the two ratios with nonzero P directly implies κω'=2Δω, which integrates to a quadratic law. Thus if two unequal masses use the same branch on overlapping nonempty κ intervals, they cannot have the same nonzero h. For a real-analytic branch on a connected interval, exact constant ratio on any open interval fixes its quadratic coefficient by analytic continuation, so even disjoint open intervals cannot evade this on the same branch. This is a conditional no-go for mass-independent passive dispersion with exact group lock; not a general no-go for interacting nonlinear hybrid modes, different branches or other phase mechanisms. A single fixed HB would need particle-dependent effective dispersion through backreaction, or another law of phase transport. Simply substituting m_b=m in the formula does not solve that problem.

## 3. Numerical verification

Actually executed /tmp/klin100/chain.py, saved unchanged as scripts/100/chain.py. NumPy2.3.5, SciPy1.17.0, float64, deterministic. A=a=.4, C=3, O=Ω0=2, h0=.24, consistent normalized units. These parameters selected for an illustrative numerical test, not fitted to measured hbar. N=256 real symmetric periodic chain dynamical matrix Ω0² Id+(C/m_b)L, L discrete positive Laplacian; diagonalize by scipy.linalg.eigh, compare sorted square roots to independent analytical dispersion at allowed Fourier wavenumbers. First nonzero k1=2π/(Na); D_fit=(ω_1−ω_0)/k1², stable evaluation by eigenvalue difference divided by sum of frequencies. This finite-k secant underestimates exact D; no least-squares fitting.
|m_b|D_fit|2m_b D_fit|max spectrum discrepancy|
|---:|---:|---:|---:|
|.5|.2399337669482105|.2399337669482105|4.44e−15|
|1|.11998042677482626|.23996085354965252|3.55e−15|
|2|.05999360035923169|.23997440143692675|2.22e−15|
|5|.023998253163754545|.23998253163754546|1.33e−15|
|10|.011999262097418199|.23998524194836396|1.33e−15|
1280 frequencies checked. Exact limiting 2m_bD=.24 all five masses. Largest finite-k relative deviation ~.0276%.

For m=m_b=2 evaluate conditional ratios:
|κ|P/κ|E_kin/Δω|
|---:|---:|---:|
|.05|.239966004144402|.2399490081111474|
|.2|.23945705867595093|.23918607127347602|
|.8|.23155799387402676|.22745392261053105|
|1.6|.20897572039458026|.19504782682189148|
The source also reports all 20 combinations of five masses and four κ. No quantum spectrum.

Free packet propagation: periodic N=4096, length Na=1638.4, x_j=(j−N/2)a. Gaussian spectral power exp[−(κ−κ0)²/(2σ²)], σ=.025, κ0=.2 or .8, initial phases centering packet, evolve by exact Fourier normal-mode multiplier exp(−iω_b T), T=40. The complex signal is a positive-frequency displacement representation, not a quantum wavefunction or physical mass density; measure |w|² centroid change independently from weighted analytical derivative of dispersion. Weight here is displacement-signal power, not canonical mode action; no claim that this centroid equals energy centroid for a broadband packet. Periodic wrap negligible at these sizes (observed agreement); not a certified infinite-line calculation.
|m_b|κ0|measured v|conditional m_b v/mean κ|
|---:|---:|---:|---:|
|.5|.2|.09541509581843803|.23853773954609506|
|.5|.8|.3515773836987858|.21973586481174112|
|2|.2|.02394317274981425|.2394317274981425|
|2|.8|.09261398282208352|.23153495705520882|
|10|.2|.004793438516033678|.2396719258016839|
|10|.8|.018801403861887906|.23501754827359883|
Max measured-predicted centroid velocity discrepancy1.06e−15; max relative signal norm error2.22e−16. This only validates free wave propagation and group formula. No independent particle lock, no boundary ray-trace, no finite-amplitude pendulum dynamics tested.

Fixed boundary negative control m_b=2, varying test m=.5,1,2,5,10: limiting h_eff=.06,.12,.24,.60,1.20 respectively. This is analytic formula evaluated numerically, not simulated particle motion. Reproduce OPENBLAS_NUM_THREADS=1 python research/scripts/100/chain.py. Next: look for actual particle-dependent hybrid branch or mass loading in a fixed boundary, keeping the same physical coupling law for all m. Need derive reciprocal interaction, not just impose m_b=m; test both phase ratios and finite-wavelength errors. If no mechanism, retain result as mechanical analogue with a material-dependent action and not a derivation of hbar. Metallic task remains deferred. First manuscript unchanged.
