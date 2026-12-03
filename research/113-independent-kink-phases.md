# 113. Independent kink phases and mixed bond pinning

2026-12-03. Continuation of 112. PROVEN: exact covariance of the specified interpolated crossing constraints under integer translations; constrained envelope identity; local symplecticity of any regular corrected generating function. NUMERICAL: two-cell constrained actions, geometric phase comparison, mixed first harmonic, independent transfer to three cells. FORMAL: local even-polynomial bond correction fitted to two small-offset action samples, not to criticality. OPEN: asymmetric bond terms, other phase definitions, multibody errors, criticality of corrected map, physical wedge/lens test. No manuscript changes.

## 1. Fixed-cell means are not suitable for this comparison

Consider b kinks with q=b*m, lift x_j=j/m+u_j, u periodic, action S=sum[(1/m+u_(j+1)-u_j)^2/2+K(1-cos(2πx_j))/(4π²)]. These are constrained lifted cycles of winding b, not necessarily stationary unconstrained orbits and not primitive rational convergents. First impose sum of u_j over cell i equal to -t_i. With P the transpose of the cell indicator matrix divided by m and Z an orthonormal basis of its kernel, u=-Pt+Zv. Projected stationary Hessian gives effective Hessian P^T H P-P^T H Z(Z^T H Z)^(-1)Z^T H P. Two-cell common shift c and half-difference a: t=(c-a,c+a). At a=0 the single-cell collective mean of 112 is recovered (sign of phase reversed). But when a≠0 the constraints are NOT covariant under a unit time shift, which mixes cell boundaries; Fourier analysis over c∈[0,1] is therefore not physically justified. The apparent mean stiffness ratio to 112 from this convention ranged 2.45383 (m4) to 1.23440 (m10); do not interpret this as an intrinsic interaction correction. Large imaginary coefficients occur. Negative control preserved as two.py.

## 2. Translation-equivariant crossing coordinate

Define continuous interpolant x(s)=s/m+sum_j C_j(s)u_j, C_j(s)=q^(-1) sum_{k in FFT bins} cos[2πk(s-j)/q]. Even q uses the real Nyquist cosine. It matches all discrete nodes and is periodic after removal of the lift. Prescribe crossings x(s_i)=i+.5 at s_i=m(i+.5)+t_i. Thus C(s_i)u=-t_i/m. For fixed t these are linear constraints; minimize locally in null space of C. Integer shift of all s_i by one corresponds to cyclic permutation of samples of the full lift, preserving action and constraints exactly. Reflection and relabeling give an even common-phase action along the symmetric two-cell family if continuing the corresponding branch. This is a chosen smooth interpolation, not a unique physical center or a proof of monotonicity between sample nodes.

For constrained stationary g=∇S=C^T mu, the envelope derivative is dS/dt_i=mu_i[-1/m-C'_i u]. This follows by differentiating each crossing constraint. No numerical differentiation needed. Numerically solve with orthonormal null basis, damped Newton, max60 steps, max25 halvings, projected residual target3e-15. Initialize t=0 from K=0 in 101 steps; continue over phase grid and offsets. At each reported two-cell state check projected Hessian positivity and forward increments.

## 3. Geometric one- and two-cell results

Use seven K references from 108, m4…10, one-cell q=m-1…m+6,32, and two-cell q=2m with t=(c-a,c+a), a=0,.025,.05,.1,.15,.2,.25. Use common phase grids 64 and128. One-cell profiles: same log-cubic interpolation in d as 112, but recomputed in the crossing coordinate and retaining signed aligned harmonics. V subtracts q32 mean as a finite reference, not exact homoclinic action. Bond sum G0=V(d)+1/2 sum A_n(d)[cos(2πn s_i)+cos(2πn s_(i+1))], n=1,2. Integer-cell phases aligned by (-1)^(nq). The sign of the geometric second harmonic is negative for the q=m profiles (unlike 112 mean-phase profiles); hence Fourier coefficients are coordinate dependent. At a=0 first and second coefficients agree with the bond sum to rounding; omitted harmonics account for the remaining action difference. No claim of exact profile agreement for all q. 

|m|geometric a2/abs(a1) at a=0|maximum relative mean-action increment error across nonzero a (relative to G0 increment)|C1(.25)/C1(0)|
|--:|--:|--:|--:|
|4|-.03878403|.00909235|-.66128658|
|5|-.02013076|.02016496|-.51810295|
|6|-.01762965|.00303647|-.37027050|
|7|-.01028690|.00628615|-.28990679|
|8|-.00866161|.00117209|-.21985734|
|9|-.00544161|.00242659|-.17333782|
|10|-.00455992|.00050265|-.13595078|

Here C1(a) is signed first cosine coefficient of the complete two-cell action as function of common shift c. At a=.25, spacing is m±.5, endpoint phases differ by half a turn. G0 has exactly zero first harmonic because cos(2πs_i)+cos(2πs_(i+1))=0 on each bond, but the actual constrained action has nonzero C1 of opposite sign to C1(0) for all seven classes. This falsifies the simple endpoint-sharing first-harmonic prescription in the chosen coordinate. Not a statement about the coordinate-invariant residue or exact physical breakup. Mean action increments agree to ≤2.02%, much better than fixed cell means.

49 two-cell profiles on each of two grids (9408 constrained cycles), 63 single-cell profiles on each grid (12096 constrained cycles), excluding continuation and endpoints. Max grid doubling differences of mean increment, C1,C2 respectively 1.67e-16,1.44e-17,1.79e-17. On N128 two-cell states max projected residual 2.35e-15, periodic endpoint difference 1.12e-16, Fourier envelope mismatch 2.70e-16, constraint residual 2.23e-16, imaginary C1/C2 1.78e-17; min projected Hessian eigenvalue .45734, min forward sample increment .0251864. These are finite-grid float64 diagnostics, not rigorous error bounds.

## 4. Local mixed pinning term and out-of-sample tests

A bond correction consistent with reflection and diagonal integer-translation symmetry is
Delta G(s,s')=[b2(d-m)^2+b4(d-m)^4] cos[π(s+s')], d=s'-s.
It and its first derivatives vanish at d=m, but mixed Hessian can change. It is a local model around m, not a global formula vanishing at every integer spacing. For two cells, both midpoints have the same common phase modulo1, giving correction to C1 equal to 2[b2(2a)^2+b4(2a)^4]. Fit b2,b4 ONLY to two residual samples at a=.025,.05, with original G0 and geometric data, not to residues or critical K. Signs alternate with m due to midpoint convention. Two-cell periodic data identify only the even part of this amplitude around m; odd terms and multibody contributions are not determined.

|m|b2|b4|held-out error at a=.1 /abs(C1(0))|held-out error at a=.25 /abs(C1(0))|
|--:|--:|--:|--:|--:|
|4|-.00105537703749|.00182445242465|.00012798|.04094615|
|5|.000337169346556|-.000611760456209|.00013984|.04403855|
|6|-.000103618247256|.000175256530046|.00007702|.02460117|
|7|.0000389903448692|-.0000673129439527|.00007105|.02235473|
|8|-.0000146508450224|.0000241740061574|.00004553|.01449332|
|9|.00000613479528409|-.0000102688271729|.00003963|.01248579|
|10|-.00000260641475014|.00000423234178840|.00002790|.00885668|

Independent test: three-cell action at t=(c-a,c,c+a), q=3m, a=.05,.1,.15,.2, common shift grid64. Spacings m+a,m+a,m-2a. Reuse b2,b4 from two-cell fit without adjustments; recompute one-cell profile at grid64. Compare first harmonic error normalized by 1.5 abs(C1_two(0)), i.e. total uniform first harmonic magnitude for three cells. 28 configurations, 1792 constrained cycles. All 28 improved; this tests a selected family of three-cell configurations, not arbitrary triples.

|m|old error at a=.2|corrected error at a=.2|
|--:|--:|--:|
|4|.28581709|.02945840|
|5|.19100222|.00979328|
|6|.15683036|.01545129|
|7|.10866063|.00183475|
|8|.09171638|.00865721|
|9|.06542941|.00004618|
|10|.05613558|.00508852|

Max projected residual in three-cell sample 2.93e-15, positive projected Hessian and positive increments for all evaluated states. The correction is fitted to constrained actions and validated on different arrays, NOT analytically derived from the discrete map. No new critical crossings, no test of delta_m or Lambda_m, no proof of global twist or exact effective dynamics. If G12≠0 then p=-G1,p'=G2 still defines a local symplectic map (112). Next: include independently measured mixed derivatives and odd-spacing terms, compute critical crossing for corrected geometric phase model, compare same generations and eventually predict physical K. Do not equate accuracy of action harmonic with accuracy of critical parameters.

## Reproducibility

Actual executions in /tmp/klin113, NumPy2.3.5 SciPy1.17.0, Python float64, deterministic. Scripts preserved under scripts/113. From that directory: OPENBLAS_NUM_THREADS=1 python two.py 64 > run64.log; OPENBLAS_NUM_THREADS=1 python geometric.py 64 > geo64.log; OPENBLAS_NUM_THREADS=1 python geometric.py 128 > geo128.log; OPENBLAS_NUM_THREADS=1 python holdout.py geo128.log > holdout.log. The first exploratory geometric run mistakenly took absolute value of second harmonic, noticed via diagonal mismatch; corrected signs and reran both grids. Only corrected results used. No interval certification, no external literature/novelty audit in this checkpoint. No connection to Planck constant established.
