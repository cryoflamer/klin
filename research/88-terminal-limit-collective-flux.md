# 88. Залежність колективного потоку від кінцевих меж і тонкий пояс

2026-12-03. Продовження 87. PROVEN: bounds, monotonicity and thin-band limit of two-terminal first-passage flux for an invertible measure-preserving map (including direct skips). NUMERICAL: all six terminal pairs at two geometric resolutions and independent samples. OPEN: convergence of rational barriers to one limiting barrier, its positive flux above breakup, and quantum meaning. No intrinsic Planck constant derived.

## 1. Exact formulation and thin-band limit

Let A⊂B be finite-area measurable domains, F=G=F_lens^5 invertible and measure-preserving on relevant trajectories, I=A, O=B^c, H=B\A. Define C(A,B) as measure of points initially in A whose next visit (time ≥1) to A∪O is in O. Includes direct skips A→O. A departure to H has finite first exit almost everywhere: images of entry cohorts with no intervening exit are disjoint subsets of finite-area H (87). Induced first-return map on terminals preserves measure and is invertible almost everywhere on these crossing sets, with return to terminals in backward time by the same argument. The outgoing and incoming crossing measures of finite-area A under this induced map agree, so reverse flux O→A equals C. No mixing or time-reversal symmetry assumed. A may have invariant subregions; their first return time to terminals is 1 and they do not contribute.

For fixed A, expanding B can only remove successful A→O first-passage events (the new exterior is a subset of the old one). For fixed B, enlarging A can only increase C, using equality to O→A and the same event inclusion for reverse-direction successes. Consequently narrowing a band by moving either terminal inward into H cannot decrease C. This statement includes direct skips; for the numerical pairs below the measured skips are zero. Not a harmonic sum of fluxes.

Define Φ(D)=μ(GD\D). Every successful event departs A on its first step; similarly in reverse terminal classification it enters exterior through B. All direct skips are successes. Hence
$$
\max(0,\Phi(A)-\mu(B\setminus A))\leq \mu(GA\setminus B)\leq C(A,B)\leq\min(\Phi(A),\Phi(B)).
$$
The stronger lower bound from the reverse direction is max(0,Φ(B)−μ(B\A)), since the two direct skip measures may differ. The weaker displayed bound suffices.

For finite-area D,E, Φ(D)=1/2 μ(GD △ D). Triangle inequality and measure preservation give |Φ(D)−Φ(E)|≤μ(D△E). If A_j⊂B_j converge in symmetric-difference measure to the same finite-area domain D*, then μ(B_j\A_j)→0, Φ(A_j),Φ(B_j)→Φ(D*), and the squeeze theorem gives
$$\lim_j C(A_j,B_j)=\Phi(D_*).$$
Consequently J_C→Φ(D*)/(2π), independent of the approach sequence under these hypotheses. This does not prove D* exists for the rational barriers in Klin, nor that Φ(D*) is positive or that a particular cantorus has a unique choice of enclosing partial barrier. If D* is invariant modulo null sets (including the interior of an intact invariant circle in the invariant annulus), Φ(D*)=0. A nonzero limit is possible only for a permeable limiting boundary, not an intact critical circle. The analytic area-error bound is too loose for current thin bands: even the smallest band area ≈7.755e−8 is hundreds of times larger than its flux ≈2e−10.

## 2. Numerical protocol

Same four barriers and k=1.4975 as 87, all combinations of pairs, common translated coordinates (P+.9,Y). Reconstruct with scripts/83/local.py barrier() at m129 and m257, prepare Shapely polygons. For each side construct entry region exactly within polygon approximation by intersection of raw entry with B\A; calculate skipped area separately (zero for all pairs at both resolutions). Instead of bounding-box rejection sample ALL polygon components via constrained Delaunay triangulation: triangle probabilities proportional to area; fold two independent uniform random numbers across u+v=1. Verify triangle sum relative difference <1e−7 and each sampled point in the band. Use exact nonlinear float64 map G for propagation, first exit into inner or exterior, no stopping at intermediate boundaries. Max time T, censor remaining trajectories. For each direction report C_T=entry area * successful count/N, censor allowance = entry area * survivors/N, binomial SE for completed-event proportion (not total systematic error). Dwell time min(τ,T), weighted volume sum gives sampled truncated estimate of accessible area. Distinguish sample fluctuations from exact inequality. Seeds 880 and 881, independent initial samples across runs, sequential RNG across pairs. NumPy 2.3.5, SciPy 1.17.0, Shapely 2.1.2. Actual commands executed:
OPENBLAS_NUM_THREADS=1 python research/scripts/88/pairs.py 129 2048 3000 880
OPENBLAS_NUM_THREADS=1 python research/scripts/88/pairs.py 257 4096 4000 881
Local source /tmp/klin88/pairs.py, import path adjusted in stored code. 24,576 + 49,152 = 73,728 trajectories. Second run wall time 30.047 s (not performance benchmark). Initial streaming execution request failed before file creation; normal synchronous commands completed. No interval arithmetic or certified geometry.

## 3. Results

All flux values below in units 1e−10. Average means simple arithmetic mean of two completed-event estimates, not optimized estimator or exact limit. m129 band areas and m257 estimates:
|inner|outer|band area m257|C avg m129|C_i m257|C_o m257|C avg m257|remaining allowance i/o m257|SE i/o m257|
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|445|1165|3.391494745e−7|1.652788|1.763951|1.698832|1.731391|0/0|.067997/.020711|
|445|1885|4.166987048e−7|1.225610|1.239038|1.206175|1.222606|0/0|.058365/.016132|
|445|275|1.672958379e−6|.689965|.753799|.932857|.843328|.051881/.131697|.046494/.100127|
|1165|1885|7.754923027e−8|1.889766|1.890983|1.913348|1.902166|0/0|.019717/.009081|
|1165|275|1.333808904e−6|1.053331|1.155008|1.097478|1.126243|.032695/.021950|.021095/.108400|
|1885|275|1.256259674e−6|1.169793|1.259420|1.185277|1.222348|.021916/.010975|.015958/.112540|

m257 counts [exit inner,exit outer,survive], from each side:
445→1165: [3518,578,0], [2546,1550,0];
445→1885: [3690,406,0], [2364,1732,0];
445→275: [3832,247,17], [85,3999,12];
1165→1885: [1262,2834,0], [3750,346,0];
1165→275: [2316,1731,49], [100,3994,2];
1885→275: [1582,2471,43], [108,3987,1].
No samples censored in three smaller pairs at either resolution. Remaining allowance is only sample censoring range, not confidence interval. At m257 measured nested area differences and direct skips zero at polygon precision. Directional estimates statistically broadly consistent, differences include finite sampling and possible discretization/roundoff. No claim of exact equality in sampled data.

Narrowest band 1165–1885: Φ1885,out(m257)=2.087649774104375e−10, C avg=1.9021656292783966e−10, ratio .91115, J_C≈3.0274e−11; m129 C avg=1.889766310488174e−10 (difference ~.66%). The geometric flux at this resolution has the recrossing excess described in 82. Accessible volume estimate sum 7.756757072965394e−8, vs area 7.754923026502027e−8 (relative .02365%); not that precise statistically. Truncated weighted volume/area for pairs in table order: 1.00722237,.99123847,.97914110,1.00023650,.99023413,.97157666. Slight values >1 from sampling, not violation of exact theorem. m129 results and m257 support monotonicity for included bands; do not compare arbitrary non-nested pairs by thickness alone. Full-band estimate changes substantially across runs, with rare crossing events and censoring; use approximate range, not claim precision. No plateau as terminal choice varies. At fixed k the observed J_C values differ by >2×. Narrowest sampled value ~3.03e−11 is near J_Φ1885≈3.32e−11, not yet a unique limit.

## 4. Context and next step

MacKay, Meiss, Percival, Transport in Hamiltonian systems (1984), DOI 10.1016/0167-2789(84)90270-7, publisher abstract verified: invariant closed curves block transport, cantori have partial flux given by action differences. J.D. Meiss, Thirty years of turnstiles and transport (2015), arXiv:1501.04364, abstract verified: flux through partial barriers from key orbit actions. These known results provide context, not verification that our particular rational branches are the required variational extrema or converge in measure. No novelty claim for elementary first-return identities or thin-band squeeze argument. To establish a nonzero selected scale, continue both odd and even Fibonacci convergents at fixed supercritical k, prove/check appropriate ordering and variational branch selection, construct limiting minimal-flux barrier with convergence in measure, then test its flux against action gaps and compare as k approaches breakup. At an invariant critical limiting curve the flux vanishes; positive flux above breakup can depend continuously on k, not a positive universal minimal quantum. No new quantum calculations or manuscript modifications.
