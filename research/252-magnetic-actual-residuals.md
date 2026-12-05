# 252. Conditioning on actual magnetic return residuals

**Normalization correction (2026-12-05, [Research 257](257-magnetic-complex-separatrices.md)).** For the actual scaled magnetic return the leading Hamiltonian is divided by 2 relative to the /8 model used below. Thus the internal generators P must be doubled; the actual amplification values are 0.1343395834, 0.0988140008, 0.5697720667, 0.4406231064. The stored JSON is retained in its original normalization. The boundary code corrections, scalar projection and residuals are unchanged.

2026-12-05. VERIFIED exact rational calculation of physical return residuals at degrees n=11,13,15,17 from accepted finite representatives of degrees n-2, and their inverse images under the homogeneous compatibility operator. NUMERICAL summary of exact ratios: no amplification in these four examples; actual inverse norms much smaller than worst-case norms. OPEN systematic cancellation, convergence/divergence, full new degree-17 checkpoint. Continuation 249–251. No priority claim, no manuscript/issue changes.

## Method (no high-degree fit)

Use scaled target coordinates X_old=h X, Y_old=h Y, h=1/sqrt(2), and scaled code Fcode(t)=f(h t)/h. All arithmetic is rational; quadratic coefficient a=-1/4, leading return Hamiltonian H6=X²Y²(X²+Y²)/8 with respect to the constant leading form in scaled coordinates. The scaled B_D has factor 8a/[D(D-1)]=-2/[D(D-1)] in 250. Compare actual and worst-case inverse in this SAME scaling and the same independent coefficient max norm; do not compare numbers directly to unscaled unit-alpha norms of 251.

For a boundary K and accepted q polynomial of degree n-2 with exact b(v), let r=q composed with I_A, t=Fcode^{-1}. The local chart
U=t(q), W=t(q+r)-t(q)
has I_A exactly equal to target A_f by construction, I_B preserves U exactly. Its coordinates have exact axis values and canonical form through the accepted order by 245,248,249. Its second reversor defect delta=W composed with I_B + W equals t(q+r composed with I_B)+t(q+r)-2t(q). It is zero through degree n-2 (checked exactly for all four cases). This chart need not be exactly canonical beyond that order. Correcting its area by an axis-fixing id+O(n-1) as in 250 affects the return first at degree n+3, hence not this test. The first nonzero odd return residual is independent of these higher-order corrections.

Calculate b as in 247, scaled inverse code via Lagrange inversion: let A(v)=sqrt(2) T^{-1}(v), A'=1/sqrt(1-v-v²/2). Then t=A composed with b^{-1}. Its kth coefficient is [v^(k-1)] A'(v)(v/b(v))^k/k. Compose q with exact center involutions using the rational/radical formulas of 244,245; q itself includes no new interior coefficients beyond the accepted polynomial. Invert (U,W) only through degree 2 to express the high-order delta in target coordinates. The one-step discrepancy is (0,d), d=delta composed with chart inverse and A_f. Only its homogeneous degrees n-1,n matter. Remove the common quadratic part of F_f by the temporary change id+T2, T2=(0,-XY/2) (250). The transformed degree-n discrepancy is (0,e) with e=d_n+(XY/2) partial_Y d_(n-1) - Y d_(n-1)/2. No products of high-degree errors or higher common nonlinear terms can contribute at degree n. Sum J^(3-i)(0,e)(J^i z) for i=0..3; the even degree n-1 sum vanishes. Integrate the resulting vector as X_H=(H_Y,-H_X). Check both vector components and membership H in W_D (D=n+1) by exact assertions. This extracts the actual physical return defect of the chosen finite representative; no trajectory fitting.

Compute epsilon=ell(H)/ell(B_D), then solve triangular internal bracket for P, including the exact final row check. Compute the exact induced max norm of the same inverse by solving for each independent unit forcing and taking maximum absolute row sum. A positive epsilon here means updating the target code by +epsilon X^(D-2). Sign of the conjugating internal generator depends on conjugation direction, irrelevant to the norm. No new accepted full jet from this computation alone.

## Results

| D | ||H|| | ||P|| | |epsilon| | actual amplification | worst amplification | actual/worst | |ell(H)|/sum |lambda_i H_i| |
|---:|---:|---:|---:|---:|---:|---:|---:|
|12|0.76381944|0.05130559|0.00421156|0.06716979|0.84636119|0.07936303|1|
|14|1.86177716|0.09198482|0.00267012|0.04940700|3.38461538|0.01459752|0.45065510|
|16|3.99461021|1.13800866|0.00164028|0.28488603|4.18720677|0.06803725|0.32747290|
|18|8.01855563|1.76658045|0.00100233|0.22031155|5.19108255|0.04244039|0.59320870|

Actual amplification = max(||P||,|epsilon|)/||H||. Projection ratio counts full symmetric coefficients, including central term once. Ratio 1 means no cancellation in the weighted sum. Thus small actual amplification is not always explained by strong annihilator cancellation. The four actual forcings use only 1.46–7.94% of the worst-case amplification; all actual ratios <1. Neither monotonicity nor asymptotic bound inferred. The absolute residual norm nevertheless grows in this finite sample. Norms depend on coordinate scale, finite representative and chosen zero free coefficients. Different gauges can change the actual forcing. In particular the exact projection does not vanish in any of the four examples.

Independent check against earlier determinant-based fits: with m=D-2, the new coefficient of K at sin^(m-2) is c_(m-2)=m(m-1) 2^((m-2)/2) epsilon (scaled code variation translated back to 246). At D=12,14,16 this recovers respectively c8=1439989/237440, c10=4177661533/370406400, c12=226767022699487/11868932275200 exactly. Thus the new extraction algorithm agrees with independent accepted calculations in 247–249, not just with structural membership. For D=18 it predicts the next coefficient in this gauge:
c14=2557138833371989969/83046964087651200 = 30.791478791122092.
This is the exact projected correction from the return calculation (250); full degree-17 conjugacy coefficient table not yet constructed/checked independently. Do not replace accepted checkpoint 249.

## Reproduction and stored data

Local /tmp/klin249.json was available, SHA-256 matched 249 manifest (98aaba989d62f3509e584338e6a399f305a322f3d777f074520b70cdaf7da4f0). Used it directly for n=17. Earlier representatives (degrees 9,11,13) reconstructed with the exact determinant solver 249, using only accepted boundary coefficients and free choices necessary through the designated degree; omitted remaining free values set to zero, as in original representatives 247–248. All determinant assertions passed. Executed /tmp/klin252-prior.py and /tmp/klin252.py with SymPy 1.14.0. Repository scripts contain the same arithmetic with portable input/output paths and a degree assertion. From repository root:
python research/scripts/252-restore-prior-jets.py 9
python research/scripts/252-magnetic-actual-residuals.py 11 jet9.json
Repeat with 11/13 and 13/15. For the most recent test: python research/scripts/252-magnetic-actual-residuals.py 17 (reads checkpoint 249). The path-adapted versions have not been separately rerun; arithmetic executed in the local versions. Complete exact H, ell(H), ell(B), epsilon and P values plus floating norm summaries stored in research/results/252-magnetic-actual-residuals.json. No expensive unrecorded numerical state; all tests are short deterministic rational calculations; n=17 chart/defect calculation about 16 s in this run. No claim of independent trajectory integration or convergence.

Next: if pursuing convergence, seek an analytic estimate on the actual residual direction and size uniformly through the induction. A small finite sample, even with every actual ratio <1, is insufficient; nonlinear repeated coefficients can still grow. A targeted continuation may use predicted c14 and checkpoint 249 to complete and verify degree 17, but not indefinitely fit higher jets as a substitute for a convergence proof.
