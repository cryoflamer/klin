# 92. Срібна критична послідовність фізично допустимої лінзи

2026-12-03. Продовження 89,91. NUMERICAL: Fourier continuation of silver circle around the same period-5 lens island as the golden experiment, Pell orbit pairs through n=11890, residue crossings, finite-size exponent near 3.03, independent physical ray and rotation checks. OPEN: limiting critical circle, variational identification and limiting flux, exact silver exponent and comparison with bronze. No manuscript change.

## 1. Search and independent Fourier diagnostics

Same unit-radius lens, k=2b, f=sin, G=F^5 in canonical (P,Y), t=asin P+Y. Silver rotation −ω_s=−(sqrt(2)−1), convergents p/q=12/29,29/70,70/169,169/408,408/985,985/2378. Parent continued from (.74570416,−.64274621). Initial scan k=1.4975 to 1.4999 by .0002, 20 radii [.0001,.025] in normalized linear metric, 2048 returns with physical test before each step. At k=1.4979 the linear rotation magnitude .4185251914 and the sampled magnitudes .41438185 at radius .00326955 and .41148004 at .00437216 bracket the target. Seed by Brent radius root, Fourier solve as in 80 and 91: G Z(θ)=Z(θ−ω_s), phase condition, normal counterterm, analytical Jacobian, up to 20 iterations, collocation tolerance3e−14. Off-grid check at 8N shifted nodes; margin h=1−|r−C2|² and flight margin min(L,2Q−L) throughout five iterates. N65→129 at k=1.4979 then step .00005 through 1.5, refine selected k at N257 and513.

|k|N|off-grid max defect|S=abs(∮P dY)|min h|min flight margin|
|---:|---:|---:|---:|---:|---:|
|1.4979|129|9.10e−15|.00003308294105801237|.09963605|.07966378|
|1.4990|129|2.79417e−9|.00017242554625060823|.08159257|.06451663|
|1.4990|257|3.38241e−12|.00017242554626352625|.08159253|.06451663|
|1.4990|513|1.32117e−14|.00017242554626353753|.08159253|.06451663|
|1.4992|129|2.91989e−7|.00019353611969976148|.07930822|.06264040|
|1.4992|257|1.99465e−8|.00019353637710677814|.07930762|.06263973|
|1.4992|513|1.20029e−9|.000193536377197148|.07930752|.06263977|
|1.4993|257|1.26671e−6|.0002035186513604522|.07819255|.06172647|
|1.4993|513|1.30669e−6|.00020350608087110983|.07818747|.06171979|
|1.4994|513|8.26063e−6|.00021304027898992522|.07706949|.06080056|

At/above .4993 these are collocation approximations, not accepted invariant curves. Worsening off-grid convergence is consistent with breakup but not proof; physically sampled points remain away from vertex and same-wall switching. Unlike Research91 wedge silver contact, no indication that geometry limits this continuation first.

## 2. Pell periodic cycles and critical parameter

Use reversor shooting and exact action derivative from 89 (same code gaps.py), n=5q, mp.dps=40. Scalar residual <1e−31, step limit5e−5, max22 iterations, full closure <1e−25, minimum separation >1e−9. Seeds found by intersecting approximate N513 curve at 1.4992 and its other four images with Y=0 (kind2) or P=k sin t/2 (kind1), interpolated 16384 samples. Float64 Newton for lower periods, high precision continuation with analytic predictor; q985 and2378 float64 direct root guesses at 1.49927 required additional seed trials, including wrong/failed roots rejected by closure and winding. At q408, continuation to 1.49932 failed step-limit; not used. No q>2378 attempted.

At common k_ref=1.499268:
|q|n|w=abs(W_A−W_B)|w'|positive R|negative R|
|---:|---:|---:|---:|---:|---:|
|29|145|1.3080566018729641427e−8|.00010887305025085317462|.275092320364413|−.281974059657706|
|70|350|7.0250931470109734714e−10|.000014865585046907440488|.210613618616383|−.214512379022729|
|169|845|5.1526328122532887191e−11|2.6562403393547682804e−6|.234237847814363|−.239132081751196|
|408|2040|3.3335303429034321456e−12|4.2185531201520551288e−7|.223619586744442|−.228030954994859|
|985|4925|2.2594855440336990879e−13|6.9836205164947564956e−8|.226033228640889|−.230556318360538|
|2378|11890|1.4867887352396910444e−14|1.1233073350852558025e−8|.220713891774525|−.225024630333037|

Positive branch residues at k=1.4992675 for q169,408,985,2378 respectively .22789794795,.20912325157,.19192819539,.14809726967; at 1.4992685 .24075316135,.23912290925,.26623246331,.32924832939. At 1.499265 q985 .08486137, q2378 .02037213; at 1.49927 q985 .43539642, q2378 1.10020219. For q169,408 at 1.49924 .05004142,.00525530, at 1.49930 1.34653904,16.86894454. Critical estimate is from crossings of successive positive residues via linear interpolation of log ratio in [1.4992675,1.4992685], not assuming golden R=.25:
q408→985 k=1.499267944124522; q985→2378 k=1.499268049618579 (both bracketed). q169→408 extrapolation 1.499268585811173 outside bracket, lower q crossings not near enough for reliable interpolation. Candidate k_c≈1.499268, not rigorous bracket. Positive branch at k>kc may have R>1; not always elliptic. No certified annular twist or variational min/minimax classification. Finite action gaps at k_ref are NOT demonstrated positive irrational flux.

## 3. Conditional critical exponent

Use finite-size ansatz of 89 w_j≈Λ^(−j)H(δ^j(k−kc)), estimator ν=log(w_a/w_b)/log[(w'_b/w_b)/(w'_a/w_a)]. For two generations take square roots of ratios to give per-generation scales. This is conditional on scaling ansatz with nonzero H(0),H'(0) and appropriate limit.

At k_ref:
|q_a→q_b|generations|Λ estimate per gen|δ estimate per gen|ν|
|---:|---:|---:|---:|---:|
|29→70|1|18.61977592|2.54235425|3.13391270|
|70→169|1|13.63398752|2.43617372|2.93405398|
|169→408|1|15.45698488|2.45482726|3.04887423|
|408→985|1|14.75349268|2.44237280|3.01407636|
|985→2378|1|15.19708544|2.44443373|3.04437524|
|29→169|2|15.93304091|2.48869778|3.03632122|
|70→408|2|14.51689840|2.44548270|2.99170895|
|169→985|2|15.10114278|2.44859211|3.03152470|
|408→2378|2|14.97364647|2.44340305|3.02923295|

Sensitivity at k_ref±5e−7: two-step q408→2378 ν=3.19631533 at 1.4992675 and 2.86692980 at 1.4992685; q169→985 respectively 3.09921045 and 2.96466529. Thus present numerical uncertainty cannot distinguish a silver exponent ~3.03 from golden value 3.011722. The two *scales* clearly differ from known golden reference Λ≈4.339,δ≈1.62795, while their ratio of logarithms remains close. No claim of same or different limiting exponents or a law ν(m). Comparison to golden is from 89; no new golden calculations. Literature: publisher abstract of "Regularity Properties of Critical Invariant Circles of Twist Maps, and Their Universality", DOI 10.1137/070687967, confirms prior comparison of golden/silver critical circles. "Renormalization for breakup of invariant tori" (Physica D, https://www.sciencedirect.com/science/article/abs/pii/S0167278904003896) publisher abstract confirms rotation-class dependence. No verified silver flux-exponent benchmark found in this search; do not transfer golden/nontwist constants to silver twist case. No priority claim.

## 4. Physical verification and reproduction

57 unique (q,k) paired records; 114 full periodic cycles. Worst recorded high precision closure 6.24632e−30. Independently reconstructed in float64, max closure3.70099e−10, checked normalized chart winding about parent (choose appropriate one of five phases), all 114 agree with −p (tol1e−6); no proof of variational ordering. Independently reconstruct ray on first circle and calculate true first hit, reflection, mirror as in 91, 311460 states, zero invalid, min h=.07769910713751504, min 2Q−L=.08326749362676855, max component discrepancy2.55351295663786e−15. Sampled ray audit, not interval validation or proof for intervening curves.

Actual local /tmp/klin92 scripts, NumPy2.3.5 SciPy1.17.0 Numba0.65.1 mpmath1.3.0. Deterministic. Saved scan.py, curve.py, roots.py, high.py, check.py. In stored curve.py output path changed from absolute /tmp/klin92 to current working directory; high.py uses repository-relative import instead of local /tmp/klin89. Run from scripts/92 with OPENBLAS_NUM_THREADS=1. python scan.py, python curve.py. Refine selected k via python import curve and calls z=curve(k,257,np.load('curve%.8f.npy'%k)); z=curve(k,513,z); np.save('fine%.8f.npy'%k,z); python roots.py. For principal runs:
|q|initial k|seed A|seed B|
|---:|---:|---:|---:|
|29|1.4992|-.906736146067263|-.9088841477310092|
|70|1.4992|1.5131494657014997|-.9067475651187429|
|169|1.4992|-.906745266791402|-.9088749583837576|
|408|1.4992|1.513158988608448|-.9067456857795205|
|985|1.49927|-.9068055965269406|-.908957299928853|
|2378|1.49927|1.513763957967022|-.9068056071198535|
python high.py q A B list_of_k > q.out; for first four q use 1.4992 1.49922 1.49924 1.49926 1.49928 1.49930 1.49932 1.49934 (408 stops at failure); q985 use 1.49927 1.499265 1.499263 1.499261 1.499259; q2378 same except last point omitted. Second run use closest completed root pair to k_ref as seed, initial its k (1.49926 for q<=408, 1.49927 otherwise), then 1.499268 1.4992675 1.4992685, save r<q>.out. python check.py reads .out in working directory. All these principal runs and check.py actually executed. Raw outputs not independently committed; key results, source and full seed/parameter schedule preserved. No manuscript changes. Next: refine residue crossing and higher Pell orders or independent standard-map silver comparison; bronze rotation [0;3,3,...] in a physically valid lens island, not necessarily same parent, before inferring ν(m).
