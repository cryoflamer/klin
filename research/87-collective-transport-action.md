# 87. Колективний масштаб дії вкладених транспортних бар'єрів

2026-12-03. Продовження 77–86. PROVEN: exact first-passage flux balance and residence-volume identity under stated measure-preserving hypotheses; conditional series conductance and mean exit times in a mixing model. NUMERICAL: four nested rational barriers, direct first-passage simulations in one layer and full band. OPEN: asymptotic full-band conductance, independence of terminal choice and irrational limit, quantum analogue, unique action constant.

## 1. Geometry of four barriers

Same map f=sin, k=1.4975, G=F^5, canonical (P,Y) and rational barriers 82–85. Reconstruct with Research 83 barrier() at m=129 and 513; translate all polygons to common coordinates (P+.9,Y), not separately centered charts. Shapely float64 clipping, initial vertices/images longdouble. Pairwise differences (zero within polygon arithmetic) give ordering D445 ⊂ D1165 ⊂ D1885 ⊂ D275 at both resolutions. Outgoing sets O_j=G(D_j)\D_j have pairwise zero-area intersections at both resolutions; incoming I_j=D_j\G(D_j) likewise at m129. This implies no multi-boundary skip in exact nested geometry if these disjointness properties hold exactly; not a certified proof for continuous curves.

|n|area D (m513)|out flux m513|in flux m513|
|---:|---:|---:|---:|
|445|.00027986947953533253|1.2500516758644318e-9|1.2500598756841204e-9|
|1165|.0002802086286737139|2.7331106579139755e-10|2.733117151936914e-10|
|1885|.00028028617791401743|2.089395691589509e-10|2.0899548497594362e-10|
|275|.0002815424404739332|4.4952115245744155e-9|4.4952880930145945e-9|

m129 fluxes in period order 275,445,1165,1885: 4.493977520263826e-9,1.2499162397858847e-9,2.732813173677858e-10,2.0806973256620227e-10. m513 sum of outward event areas 6.2275138353891955e-9, union 6.227513835387968e-9. But union of D equals outermost D275 with flux 4.4952115e-9, intersection equals D445 with flux 1.2500517e-9. Thus sum measures aggregate crossings of multiple thresholds, not escape through whole nested structure. The four boundaries approximate one annular region near a golden circle, NOT a complete independent hierarchy of all barriers. No irrational limit asserted.

## 2. Conditional mixing-network model

Set A_j=area D_j ordered inward to outward, S_j=A_j−A_(j−1), A_0=0; four disjoint layers. Assuming nearest-neighbor transitions and uniform re-randomization within a layer each step, symmetrized flux f_j=(Phi_out,j+Phi_in,j)/2 is used as conductance between j,j+1, exterior absorbing. Q_(j,j+1)=f_j/S_j, Q_(j+1,j)=f_j/S_(j+1); diagonal =1−sum other probabilities including escape. This is a stochastic model, NOT the actual deterministic transition history. For stationary boundary densities, current constant and potential drops I/f_j, hence f_series=(Σ1/f_j)^−1. Mean exit times from layer j solve (I−Q)T=1. Multiplying by S_j and summing telescopes gives f_j(T_j−T_(j+1))=A_j, T_(N+1)=0, hence T_j=Σ_(i≥j) A_i/f_i. Symmetric weighted Laplacian eigenvalues give model relaxation rates.

Actual m129 numerical model: S=[2.79869476e-4,3.39150819e-7,7.75491900e-8,1.25624813e-6]; f_series=1.055137644087146e-10, J_series=f_series/(2π)=1.6793037169880625e-11; T_1=2656056.80173647, vs single outer A_4/f_4=62640.29022528, factor ~42.4. Eigenvalues of I−Q: [3.76597813e-7,.00320047346,.00391555665,.00733612701]. Resistance shares [8.44%,38.61%,50.60%,2.35%]. Taking just inner+outer boundaries gives f_series=9.779938381225027e-10; adding D1165 gives 2.1359923447009416e-10; all four gives 1.055137644087146e-10. This model scale depends strongly on selected subdivision. No claim of numerical stability as more rational approximants added, nor that reciprocal fluxes of approximants of one cantorus can be summed infinitely as distinct serial barriers.

## 3. Exact collective first-passage flux and volume identity

For an invertible measure-preserving map G and measurable finite-area band B=D_o\D_i, assume regular invertibility for all needed forward/backward trajectories; partition entry set E=B\G(B) into E_i from inner D_i and E_o from exterior D_o, and exit set X=B\G^-1(B) analogously. For entry z, τ(z)=min{t≥1:G^t z∉B}. Entry sets G^j(E∩{τ>j}) for j≥0 are disjoint: otherwise a point has two different last entry times without intervening exit. Sum of their measures ≤area B. Consequently τ finite for almost every entry, ∫_E τ dμ=area B_access≤area B, where B_access is the set of points of B with a finite backward entry (up to null sets). No assumption of mixing. Thus
$$S_{\rm access}=\Phi_i^{\rm ent}\bar\tau_i+\Phi_o^{\rm ent}\bar\tau_o.$$
Likewise the first-exit map z→G^τ(z) is piecewise measure-preserving and bijective modulo null sets onto the post-exit set G(B)\B (finite-area argument applied to backward trajectories). Denote C_ab=μ{z∈E_a:exit on side b}. If no direct skips of the band and both terminal crossing flows balance separately (as for exact nested D_i,D_o under measure-preserving bijection), row/column sums coincide for each terminal, so C_io=C_oi. Define C=C_io and J_C=C/(2π). This is a collective transport scale between specified terminals, independent of any artificial subdivision of the band, because τ and exit classification use only these terminals and exact dynamics. It can change with terminal choice or with actual map; not fundamental ℏ. If direct skip exists, need account separately for it, not apply two-terminal balance blindly.

## 4. Direct test in B=D1165\D445

Use largest incoming component from inner (G D445\D445) or outer (D1165\G D1165). Rejection sample uniform in its bounding box, accept polygon membership; component accounts for virtually all measured entry flux. Verify initial membership in B; integrate exact G using five map steps until first exit, classify inner/outer. Prepared Shapely contains_xy in common coordinates, float64 trajectory; polygons approximate actual boundaries. No quantum experiment. Initial attempt with full multipolygon bounding box timed out due tiny distant components; choose largest, justified by measured area fraction, not fitted dynamics.

m129, N2048, seed87, T1000 inner entry; m257, N4096, seed88, T2000 for each side. At 100 returns survival .97998047 (m129), .97607422 (m257), vs mixing model .63753; at 200 .35888672/.36523438 vs .40644; at 500 .02392578/.03149414 vs .10531. This is comparison of entrance-conditioned nonuniform ensemble with model that resets uniformly every step; not assertion of failure for a uniform initial one-step ensemble.

m257 exact simulated counts at t1000, inner entry fractions back .86132812, onward .13769531, surviving .00097656; outer entry fractions exit inner .62036133, exit outer .37646484, surviving .00317383. Both samples all exited by t2000. Entry fluxes 1.2500245874732943e-9 and 2.733077134726469e-10. Final cross probabilities .138671875 and .622314453125, respectively.
|entry|mean dwell|sample SE mean|cross flux|binomial SE flux|
|---|---:|---:|---:|---:|
|inner|200.95166015625|1.78773311219|1.7334325334102323e-10|6.75020698e-12|
|outer|320.9453125|2.62190969914|1.7008334024457444e-10|2.07034176e-12|

Fluxes consistent within sampling errors; same RNG seed used in each run, do not assume independent estimates for combined statistical inference. Mixing series conductance for these two entry fluxes 2.2427238073712892e-10, simulated cross flux about 24% lower. Entry-weighted dwell volume 3.389113455980292e-7, compared to geometric shell area at m513 3.3914913840244485e-7 (m129 3.3915081902916554e-7), relative difference ~0.0701%. Sampling uncertainty on volume of order several e-9 (conservative sum of individual SE contributions ~2.95e-9), so do not infer 0.1% numerical precision or prove whole shell accessible. The independent time and area measurements are consistent with exact identity and almost complete accessible volume; unresolved geometric and sampling errors remain.

## 5. Full band B=D275\D445, intermediate barriers not used as stopping conditions

Executed m129 N2048 each side, T3000, seeds90 and91. Measure C across full selected band, not four separate steps or mixing approximation. All initial points inside band. Results:
|t|inner-entry exit inner|inner-entry exit outer|survive|outer-entry exit inner|outer-entry exit outer|survive|
|---:|---:|---:|---:|---:|---:|---:|
|100|.02587891|0|.97412109|0|0|1|
|200|.57275391|0|.42724609|0|.80419922|.19580078|
|500|.87158203|0|.12841797|0|.93066406|.06933594|
|1000|.90136719|.02685547|.07177734|.00537109|.95898438|.03564453|
|2000|.92382812|.05419922|.02197266|.01367188|.97460938|.01171875|
|3000|.92773438|.06201172|.01025391|.01611328|.97900391|.00488281|

At T3000 measured cross-flux estimates 7.750945432245164e-11 and 7.24324629095832e-11. If all remaining sampled trajectories exit opposite side, add at most 1.2816523943082556e-11 and 2.1949231184722182e-11 respectively to the sample estimates. These are censoring ranges for the finite samples, NOT confidence intervals or rigorous bounds for true flux. Approx binomial standard errors of completed cross events ~6.7e-12 and ~1.25e-11, plus systematic polygon/trajectory errors. J_C from completed events ≈1.15–1.23e-11; not a final common asymptotic value. Truncated mean dwell 328.69775390625 (inner),269.1318359375 (outer). Since right censoring remains, no claim of full volume identity numerical verification for entire band. Mixing model of entire band ignoring intermediate barriers has grossly wrong exit probabilities; four-layer series estimate 1.055e-10 closer but not established accurate, and sampling/censoring prevent precise rejection based only on full-band final estimates. Need larger samples, m refinement and longer trajectories for asymptotic result.

## 6. Interpretation and reproducibility

The collective C is a more meaningful classical candidate than arbitrary sum or minimum of J_j: it directly encodes correlations and first-passage through entire selected band. It is measured both directions and connected to residence times via exact volume relation, yet depends on chosen terminals, does not establish unique internal quantum or minimal action. Quantum transport of this full band not computed; no universal scaling claim. Distinguish two-terminal C from one-step turnstile flux, and from sum of positive POVM traces. To seek a system-selected scale, vary terminals, test stability in critical/irrational limit, or use physically specified components; only then compare quantum transport using fixed region definition. No new priority/literature audit; identities are elementary measure-preserving transport/recurrence and series network algebra, not claimed novel general theorems. Manuscript unchanged.

Actual runtime NumPy 2.3.5, SciPy 1.17.0, Shapely 2.1.2. Saved scripts/87/collective.py (completed geometry portion; initial extended full polygon matrix calculation timed out at m513 after geometry, not used), network.py, entry_both.py, full_band.py. Imports adjusted to repo 83 path, source of collective.py corresponds to successfully executed m129 geometry and completed portion of m513. Commands:
OPENBLAS_NUM_THREADS=1 python research/scripts/87/collective.py 129 (also 513)
OPENBLAS_NUM_THREADS=1 python research/scripts/87/network.py 129
OPENBLAS_NUM_THREADS=1 python research/scripts/87/entry_both.py 129 2048 1000 87 0 (original diagnostic before adding dwell output; same sampling algorithm)
OPENBLAS_NUM_THREADS=1 python research/scripts/87/entry_both.py 257 4096 2000 88 0 (also side 1)
OPENBLAS_NUM_THREADS=1 python research/scripts/87/full_band.py 129 2048 3000 90 0 (also 91 1).
No assertion of full numerical interval certification. 
