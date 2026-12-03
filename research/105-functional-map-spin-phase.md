# 105. Точна спінова реалізація функціонального відображення та фазового підйому

2026-12-03. Продовження 34,77,95–96,104. PROVEN: local exact realization of the original functional return by three classical spin Hamiltonian flows; full frame reconstruction reproduces the generating-action cocycle up to gauge and constant; pure parallel transport generally does not; mechanical action normalization and axial phase law remain independent of the reduced map. VERIFIED: 576 numerical return steps at two tolerances and 20 additional oscillator returns, with independent Cartesian integration of spin and two tangent vectors. OPEN: physical boundary realizing these Hamiltonians without an externally prescribed switching law; unique physical action normalization and quantum dynamics. First manuscript unchanged.

## 1. Original map and symplectic realization

From Research34,96 use T(p,q)=(p',q'), p'=A(q)-p, q'=B(p')-q. For original functional family A(q)=k f(q), B(p)=2 f^{-1}(p), where p=f(X), q=X+Y. Local regular branches, A,B analytic near zero, A(0)=B(0)=0. Use V_A'=A, V_B'=B, both zero at zero. The physical semicircle primitive from 96 is λ_phys=-S0[p dq+dQ(p)], Q(p)=sqrt(1-p²), S0=P0 R>0. Thus ω_phys=dλ_phys=-S0 dp∧dq. The chart is local; this is not a claim for all admissible rays or for f without a regular inverse.

Take a classical spin with angular momentum magnitude j>0, oriented sphere form ω_spin=j n·(δ1n×δ2n). Standard sphere Hamiltonian structure: "Hamiltonian Dynamics of Classical Spins", Physics 8(1), 23 (2026), https://www.mdpi.com/2624-8174/8/1/23 (indexed text on the sphere symplectic form inspected). Sign convention i_X ω=-dH. With z=n_z and q=atan2(n_y,n_x), n=(sqrt(1-z²) cos q,sqrt(1-z²) sin q,z), pullback ω_spin=-j dz∧dq. For now z=p (normalized symplectic form). At fixed physical S0 and arbitrary j, choose z=b p with b=S0/j, leave q unchanged. Then pullback is exactly -S0 dp∧dq on |bp|<1. Need also a single azimuth chart. Thus matching the physical form does not itself select j; different j imply a different local embedding/available domain. No global symplectic equivalence of a sphere and the open billiard chart asserted.

Use three unit-duration stages in normalized time, h_i=H_i/j:
h_R=-π n_x,
h_A=-b V_A(-q),
h_B=-b V_B(z/b).
Physical energy for stage duration Δt is j h_i/Δt (h_i is dimensionless generator); time can be reparametrized in each stage. For sphere Hamiltonian h, n_dot=-(∇h)×n. Equivalently for z=p b, p_dot=H_q/S0 and q_dot=-H_p/S0 when h=H/j.

R: rotation about x by π sends (p,q)→(-p,-q) in the local chart.
A: q fixed, p_dot=A(-q), hence p→A(q_old)-p_old.
B: p fixed, q_dot=B(p), hence q→B(p')-q_old.
This is an exact time-one composition, including nonsymmetric f. Hamiltonian extensions away from chart may be made with a smooth cutoff equal to one on the compact path set; only local equality claimed. These are programmed Hamiltonian stages, not a derived static magnetic material or physical wall interaction. Switching can be made a time-periodic drive; autonomous suspension with an additional clock and conjugate action is formal and is not an actual energy-conserving billiard implementation.

## 2. Two distinct classical phase laws

Choose local tangent frame e_q=(-sin q,cos q,0), e_2=n×e_q. An oriented tangent unit vector e=e_q cos θ+e_2 sin θ has Levi-Civita parallel transport law θ_dot=-z q_dot. This follows from e_2·d e_q=z dq. For a closed path Γ_geo=-∮ z dq, equal modulo 2π to the oriented sphere area with the conventions here. Background on classical vector geometric phase: N. Manini, Berry's geometric phase: a review, https://materia.fisica.unimi.it/manini/berryphase.html (indexed example inspected).

There is a second classical frame law, with an axial rotation in addition to parallel transport:
n_dot=W×n, e_dot=W×e,
W=n×n_dot-h n=-∇h+(n·∇h-h)n.
The relative angle obeys θ_dot=-z q_dot-h. This choice is not a consequence of the reduced spin flow alone. It has a direct classical Hamiltonian realization on T*SO(3): use spatial angular momentum L=-j n, j=|L|, and the degree-one homogeneous extension H_ext(L)=|L| h(-L/|L|). The usual spatial angular velocity ∇_L H_ext is exactly W, and L_dot=W×L; the orientation frame is reconstructed by the same W. This is an engineered momentum-dependent Hamiltonian, not the usual positive quadratic kinetic energy of a free rigid body. The reduced dynamics fix |L|; the physical sign convention for the sphere follows from n=-L/j. For the R stage W=π e_x, so the full frame is rigidly rotated by π. All derivations are classical; no ℏ or quantum wave function inserted.

With λ=-S0 p dq, ω=dλ, i_X ω=-dH, Cartan identity gives L_X λ=d(λ(X)-H). Thus the frame phase is
Δθ=∫(λ(X)-H)dt/j
and its differential is (T*λ-λ)/j for the complete composition. This is the standard action-type lift of a Hamiltonian flow, not a novelty claim in prequantization; the result here is its explicit realization for T_AB. The rotation R preserves λ at the endpoint, so its contribution to the phase is constant modulo 2π on the connected local chart; evaluating at p=q=0 gives π (the full tangent frame rotates by π even though n remains fixed). A contributes b V_A(q), B contributes b[V_B(p')-p'B(p')]. Therefore
$$\boxed{\Delta\theta=\pi+b[V_A(q)+V_B(p')-p'B(p')]\pmod{2\pi}.}$$
For the physical HB action ℓ_phys from 96,
ℓ_phys=S0[2+Q(p)-Q(p')+V_A(q)+V_B(p')-p'B(p')],
so Δθ=ℓ_phys/j+(π-2b)-b[Q(p)-Q(p')].
The difference is only a constant per return and a coboundary (change of local phase origin). For paths with the same endpoints and return count the relative frame phase is the relative physical action divided by j. For closed orbits of the same period the same holds. Arbitrary physical reflection/propagation phases have not been computed: this is a match to the ideal action primitive already specified in 96.

The pure parallel transported marker lacks the -∫h dt term. It generally has a different phase, even for closed orbits. Thus merely attaching a vector obeying parallel transport does not reproduce the discrete action. The axial law is crucial and could be tested by independent physical phase observation. Moreover, for a fixed spin magnitude j0, add (|L|-j0) g(n) to H_ext for arbitrary smooth g. On |L|=j0 its contribution to ∇_L H_ext is -g(n)n. It leaves the reduced map and spin trajectories exactly unchanged, but adds -∫g dt to the full-frame phase. This is state-dependent in general, not necessarily a common phase or endpoint gauge. Thus even specifying a spin embedding and symplectic normalization does not force the particular lift. The homogeneous extension is a concrete sufficient model, not a selected physical law. Neither reduced trajectories nor their topological degree determine j.

## 3. Oscillator test and actual independent computation

For A=kq,B=2p, k=1, T is a quarter turn in (p,q-p), T^4=identity. V_A(q)+V_B(p')-p'B(p')=(pq-p'q')/2, a coboundary; full frame phase over four returns is 4π mod 2π, regardless of amplitude, while pure geometric phase may be nonzero and amplitude dependent. This recovers the 96 cancellation in the phase lift (constant per return need not equal optical constant).

Actual numerical computation in Python tool, NumPy 2.3.5, SciPy 1.17.0, float64, deterministic, source saved as research/scripts/105/spin.py. Normalization b=1. Integrate Cartesian equations for n and two independent tangent vectors: one with W_geo=-∇h+(n·∇h)n, one with W_full=W_geo-h n. Also integrate h itself. DOP853 per stage t∈[0,1], rtol=1e-9 or 1e-12, atol=.05 rtol. No use of target map for numerical evolution; compare actual spin endpoints to target recurrence and actual reconstructed angle to action formula and geometric+dynamic sum; measure maximum norm and orthogonality defects at return endpoints. Monitor n_x>.5 and |n_z|<.4 at integrator output nodes (not interval certification). At each tolerance 3 functions id,sin,quad=x+x²/2; k=.6,1,1.6; four initial phases on radius .025 circle in (p,q); 8 returns each. 36 runs,288 returns,864 stage integrations per tolerance. Max errors:
|rtol|map endpoint Euclidean|phase (wrapped rad)|norm/orthogonality|
|---:|---:|---:|---:|
|1e-9|5.31583796e-10|4.18539416e-9|1.44430545e-9|
|1e-12|5.40750802e-13|4.01713945e-12|5.71431791e-13|
At fine tolerance min sampled n_x=.9966598291183022, max sampled |n_z|=.08166456804815295. Coarse values .9966598291156936,.0800019508520727; differences in sampled maxima reflect adaptive nodes, not a trajectory accuracy estimate.

Additional five oscillator runs at k=1, initial p=q=r, four returns, rtol=1e-12:
|r|pure geometric phase (rad)|full frame phase mod 2π (rad)|
|---:|---:|---:|
|0|0|-2.14071816e-12|
|.01|.000542464706260|-2.08516055e-12|
|.05|.013553765992104|-1.73389839e-12|
|.1|.054117029044717|-1.44748122e-12|
|.2|.214906422213149|-1.14028644e-12|
Full phase is zero mod 2π analytically; geometric phase increases with these sampled amplitudes. At r=.2 ∫h=-12.351464192146452, Γ_geo=.214906422213149, difference equals 4π within numerical error. This is a test of the explicitly specified classical frame law, not a measurement of a physical billiard. 596 returns and 1788 stage integrations total (counting repeat tolerance and oscillator controls). Reproduce OPENBLAS_NUM_THREADS=1 python research/scripts/105/spin.py. The session-based container execution was unavailable; Python tool executed the final source successfully. No experimental spin system, no quantum spectrum, no actual wall scattering verified.

## 4. Interpretation and next step

This closes a mathematical connection between the original functional map, a sphere with classical action j, and a specified independent mechanical phase degree of freedom. It is stronger than arbitrarily writing exp(iℓ/h) at the map level because a concrete classical frame reconstruction yields it. But the Hamiltonian switching and homogeneous extension were chosen, and axial modifications demonstrate nonuniqueness. No identification of j with hbar. Topological lattice result 104 does not determine j either. A physically fixed boundary would have to supply both the action normalization and the appropriate frame coupling. Next useful check: derive a stationary collision model with an internal rotor whose reduced collision map and physical frame rotation agree with the two HB shift laws, and independently measure/compute its angular momentum rather than choosing it through a chart. If rotor action remains continuous, document this and return to the intrinsic area/metallic directions rather than endlessly adding auxiliary assumptions. Metallic task remains deferred; manuscript unchanged.
