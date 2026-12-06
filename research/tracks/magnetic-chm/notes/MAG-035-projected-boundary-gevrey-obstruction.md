# MAG-035. Резонансна матриця провідних граничних стовпців: точний порядок Жевре

2026-12-06, #50, окремий скінченний крок за запитом автора. PROVEN (continuous model MAG-034, restricted leading-column gauge): exact projected boundary matrix by residue substitution; triangular formal inverse; fixed-offset asymptotics with uniform factorial-tail bound; Gevrey-2 upper bound for every analytic scalar forcing and matching Gevrey-2 lower bound for a sufficiently high monomial forcing. Thus the restricted operator does not admit an analytic right inverse on all analytic germs. VERIFIED 4 exact direct chart comparisons, exact finite inverse sequence to k=48, normalized entries up to k=256, exact tail-margin inequality. OPEN additional free B_(4l+2) columns, genuine higher-order code response, discrete map and full CHM. Вихідний HEAD 9169a7e97c36af7dd603919ce020150d818b6f50. #9/#10 and checkpoint 263 unchanged; D30 uncorrected. External priority not checked.

## 1. Exact diagonal functional without inverse-coordinate series

Use H=H4+H6, A=1+(x²+y²)/12 and analytic noncanonical chi=(u,v) from MAG-034. Thus uv=xy sqrt(A), det Dchi=J, j=J∘chi^(-1). The continuous equation is solved after compensating the diagonal of T=(S∘chi^(-1))/j. Let z=(uv)². For any analytic S,
[z^k] ΠT = Res_{u=v=0} (S∘chi^(-1)) du dv/[j u^(2k+1)v^(2k+1)]
= Res_{x=y=0} S dx dy/[(xy)^(2k+1) A^(k+1/2)]
= [x^(2k)y^(2k)] S A^(-k-1/2).
Here Res is normalized iterated Laurent coefficient of x^-1 y^-1. Change of variables holds since u=x times an analytic unit and v=y times an analytic unit, tangent to identity. Equivalently integrate the holomorphic two-form off the two axes over a sufficiently small product torus; its image under chi is homologous to the corresponding product torus via the homotopy of the two units to 1. The Jacobian cancels exactly. No expansion of chi^-1 is necessary. The diagonal functional depends on the product uv, not on how its factors are apportioned between the coordinates. This is a residue identity, not just asymptotic.

## 2. Restricted leading-boundary operator

In the MAG-009 notation a=f2=-1/6, B_D polynomial with even-even symmetric coefficients 8a(i−2)(D−2−i)binom(D,i)/[D(D−1)], 4<=i<=D−4. Retain ONLY the columns D=4l, l>=2, as a model restriction (set the free leading columns D=4l+2 to zero). Also omit higher-degree true code response to each individual coefficient; these are NOT the exact full CHM linearization. Put C_l=[x^(2l)y^(2l)] B_(4l)≠0, hat B_(4l)=B_(4l)/C_l, a_l=C_l δf_(4l−2). This a_l is a normalized sequence, not the quadratic coefficient a of MAG-009.

Define beta_(l,i)=(i−2)(4l−2−i)binom(4l,i)/[(2l−2)^2 binom(4l,2l)] for allowed even i, and zero otherwise. In particular beta_(l,2l)=1 and 0<=beta<=1. Project Σ a_l hat B_(4l) by §1. Required diagonal equation with given s(z)=Σ_{k>=2}s_k z^k is
Σ_{l=2..k} T_(k,l) a_l=s_k,
T_(k,l)=[x^(2k)y^(2k)] hat B_(4l) A^(-k-1/2).
T_(k,l)=0 if k<l, T_(k,k)=1. For d=k−l>=0,
T_(k,l)=(k+1/2)_(2d)/(12^(2d)(2d)!) Σ_{p=0..2d} binom(2d,p) beta_(l,2k−2p),
where (q)_r is rising factorial. All entries nonnegative: total increment in x²,y² is 2d even. Formal inverse unique in this restriction, no finite-order compatibility obstruction. Central B coefficients grow at most exponentially in l (obvious bound from binomial coefficients and rational factor), so multiplying/dividing by C_l cannot remove factorial lower bound; for upper bound |C_l|>=40|a| by MAG-009.

## 3. Uniform scaled kernel

Set b_k=36^k a_k/(k!)², h_k=36^k s_k/(k!)², K_(k,d)=36^d [(k−d)!/k!]^2 T_(k,k−d), 1<=d<=k−2; extend K=0 otherwise. Then
b_k=h_k−Σ_{d=1..k−2} K_(k,d)b_(k−d).
For fixed d, all involved indices 2k−2p differ from center 2(k−d) by bounded even integers, so beta->1, and sum->2^(2d). Rising factorial ~k^(2d), factorial ratio ~k^(-d). Therefore K_(k,d)->1/(2d)!, and in particular T_(k,k−1)/k²->1/72.

Uniform bound for all allowed k,d:
0<=K_(k,d)<= (k+1/2)_(2d) [(k−d)!/k!]^2/(2d)!
<= (3e)^(2d)/(2d)!.
Indeed beta<=1, sum<=2^(2d) cancels 36^d/12^(2d). Each rising factor <=3k as d<=k−2. Product of largest d integers from 1..k is at least (k!)^(d/k)>=(k/e)^d (geometric means, or integral of log). This gives the asserted uniform bound. It is summable with any fixed exponential weight in d, so dominated convergence applies to such weighted sums over d. Limiting generating series Σ z^d/(2d)!=cosh sqrt(z). Do not infer an exact convolution for finite k.

## 4. Gevrey upper bound and rigorous divergent monomial example

For analytic s, |s_k|<=M R^k for some M,R, so h_k also exponentially bounded. Choose L>max(1,36R) large enough that Σ_{d>=1}(3e)^(2d)L^(-d)/(2d)!<1/2. Induction in the recurrence gives |b_k|<=2M L^k (enlarge M if needed), hence |a_k|<=2M (L/36)^k(k!)². This is Gevrey order at most 2 in z, equivalently at most 1/2 when graded by original even code degree 4k−2, using Stirling and absorption of exponential factors; same estimate for δf coefficients because |C_k| bounded below.

For a lower bound, choose analytic s(z)=z^m with m sufficiently large; then b_k=0 for k<m and b_m>0. The threshold m is chosen by the following limit, not a claim that m=8 is already sufficient for an infinite proof. Put q=1/4. Uniform bound of §3 and dominated convergence imply
K_(k,1)−Σ_{d even>=2} K_(k,d) q^(1−d)
 -> 1/2−Σ_{d even>=2} 4^(d−1)/(2d)! > q.
The series starts at 1/6, and the ratio of successive even-d terms is at most 16/(5·6·7·8), so sum<=35/208<1/4, and the margin above q is at least 17/208. Thus there exists m0 such that for all k>m>=m0, the displayed finite-k quantity is >=q.

Let c_k=(-1)^(k−m)b_k, c_m=b_m>0. For k>m the recurrence is
c_k=Σ_{d=1..k−m}(-1)^(d+1)K_(k,d)c_(k−d).
Inductively assume c_j>0 and c_j>=q c_(j−1) through k−1. All odd-d terms nonnegative. For even d, c_(k−d)<=q^(1−d)c_(k−1). Therefore
c_k >= [K_(k,1)−Σ_{d even>=2}K_(k,d)q^(1−d)] c_(k−1)>=q c_(k−1)>0.
Base step is included (no even terms when k=m+1). It follows that |b_k|>=b_m 4^(-(k−m)) and
|a_k| >= C (k!)²/144^k, C=b_m 4^m>0.
So even polynomial diagonal forcing can have divergent unique formal code in this restricted model. No Gevrey bound of order s<2 in z can hold for this example (factorial dominance over any exponential), and the general upper bound matches order 2 exactly. In original code degree 4k−2 this corresponds to sharp Gevrey-1/2 for this example, not for the actual full physical solution. The diagonal forcing z^m is admissible analytically in the continuous problem, since original S=Jchi (uv)^(2m) composed with chi (i.e. Jchi (xy sqrt(A))^(2m)) is analytic symmetric even-even and divisible by x⁴y⁴ for m>=2.

This proof is an obstruction to the restricted leading-column analytic right inverse; it is not an obstruction to every analytic right inverse for all available CHM code coefficients. In particular the restriction B_(4l+2)=0 is a substantive choice. The exact true return code variation has higher terms not included here. The model forcing is chosen, not the measured physical nonlinear remainder.

## 5. Verification

Executed /tmp/mag035.py locally, using Python Fraction and SymPy QQ; exit 0. Exact matrix and scaled values k=16,32,64,128,256 with d=1..4. Independent direct coordinate projection via MAG-034 inverse jets checked T_(l,l)=1 and T_(l+1,l) at l=2,3,4,6, 4 cases PASS. Exact normalized inverse monomial recursion for m=8, b_8=1 through k=48, every step alternating signs (40 steps); this finite diagnostic is not the proof of the general sufficiently-large-m example. |b_k/b_(k−1)| at k=9,12,16,24,32,48 respectively .54440943,.37060639,.38262905,.39249076,.39652994,.39999746; unscaled ratios 1.22492122,1.48242556,2.72091770,6.27985222,11.27907391,25.59983766. Exact rational tail bound 35/208 and margin 17/208 asserted. [Script](../scripts/MAG-035-resonant-boundary-matrix.py) retains executed calculation, changes only local dependency path to repo relative and comments, readback verified. Repo wrapper not separately run. No new full physical jets, no trajectories or discrete inversion.

## 6. Next bounded direction: use the omitted free columns

The available nonresonant leading columns D=4l+2 cannot simply be neglected in an analytic reorganization. Normalize hat B_(4l+2) by either of its equal central-neighbor coefficients at i=2l,2l+2 (for l>=2). The projected coefficient at z^(l+1) is exactly −(l+3/2)/6: degree difference 2 forces the linear A^(-l-3/2) correction, and the two contributing coefficients are each 1. There is no z^l contribution. The free column thus directly controls the next scalar condition. This may enable a coupled analytic right inverse using both families, but canceling just the first subdiagonal does not establish it. Next: analyze both transformed families jointly (or actual higher-order code response) with uniform bounds; keep separate from discrete resonances. Do not interpret the restricted divergence as proof of nonexistence of analytic CHM. Full CHM OPEN.
