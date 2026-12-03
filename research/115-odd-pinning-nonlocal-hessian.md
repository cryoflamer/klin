# 115. Odd bond correction and non-neighbor Hessian obstruction

2026-12-03. Continuation of 114. PROVEN: constrained-action Hessian formula on regular branches; nearest-neighbor bond sums have zero Hessian between non-neighbors. NUMERICAL: cubic/quintic transfer tests, parity dependence, nonzero distant mixed derivatives with two different phase interpolations. OPEN: origin of parity dependence, irreducible three-body vs longer-range pair terms, criticality of extended model. No manuscript changes.

## Odd pinning transfer

Use geometric crossing constraints of 113 and its recorded even coefficients b2,b4. For each m4…10 at K reference of 108, define z_i=d_i-m and midpoint s_i+d_i/2, full lifts. Complex first Fourier coefficient of action as function of common shift c is C=2 mean(S(c) exp(-2πic)); model correction b3 f3 + b5 f5, where f_j=sum z_i^j exp[2πi(s_i+d_i/2)]. Fit real b3 (or real b3,b5 jointly) by least squares of real and imaginary residuals normalized by b|A1(m)|; b=number of kinks. Even coefficients frozen; no fitting to criticality. Five training arrays of three cells, four unseen three-cell arrays, five unseen four-cell arrays; offsets listed explicitly in odd.py. Gauge fixed as in 114 (no linear term). Cubic plus quintic design condition number 76.81 (unscaled columns). Phase grids64 and128. Each run 98 multi-cell profiles + 63 one-cell profiles; 10304 and 20608 constrained cycles respectively, excluding continuation. Max projected residual on 64 grid 2.84e-15, on128 grid 1.98e-15. All reported local projected Hessians positive and forward sample increments positive. Grid doubling max absolute b3 change 1.04e-15; maximum normalized error change 9.37e-12 for quintic, 2.77e-12 for cubic. Not rigorous error bounds.

|m|b3 cubic only|three held-out RMS before|three RMS cubic|four RMS before|four RMS cubic|four RMS cubic+quintic|
|--:|--:|--:|--:|--:|--:|--:|
|4|.000391315411094|.01697564|.00103477|.01154697|.00225254|.00152352|
|5|.000183074023261|.01120197|.01362775|.00533781|.00673221|.00479686|
|6|.0000384046494785|.00895602|.00020207|.00621162|.00114634|.00097687|
|7|.0000110119802250|.00313556|.00440152|.00138983|.00218114|.00156307|
|8|.00000533490601214|.00503433|.00005287|.00350367|.00061196|.00059762|
|9|.000000958920408936|.00108734|.00176334|.00042619|.00088852|.00064220|
|10|.000000921566858191|.00296374|.00005169|.00206137|.00034949|.00036798|

Global RMS (base, cubic, cubic+quintic): training .00526223,.00106677,.00093108; held-out three .00877504,.00546829,.00300312; held-out four .00559396,.00287239,.00205751. Cubic improves 24/28 three and 19/35 four cases (difference >1e-12); quintic improves 27/28 and 22/35. Alternating equal-offset four-cell arrays have zero odd correction. Cubic improves classwise RMS for all even m but worsens it for odd m. Quintic does not resolve this systematically (four-cell m7,9 still worse than base). No physical parity claim: interpolation and coordinate definition may produce or amplify the effect. No new critical crossings.

## Exact derivative and structural test

For the chosen crossing coordinates t_i, constraints C_i(t_i)u=-t_i/m, let g=∇S=C^T μ, H=∇²S, b_i=1/m+C'_i u. Assume regular smooth constrained stationary branch, full row rank C, invertible constrained Hessian. Differentiate the KKT equations for all independent t_j:
[H,-C^T; C,0] [U; M] = [C'^T diag(μ); -diag(b)],
where U columns are ∂u/∂t_j and M columns ∂μ/∂t_j. Envelope gradient -μ_i b_i yields effective Hessian
H_eff=-diag(b) M-diag(μ)[C' U+diag(C''u)].
This is an exact formula on that branch, not a finite-difference ansatz. For any action sum G(t_i,t_(i+1)), non-neighbor Hessian entries must be zero (cyclic indexing, b>=4). The same holds under one-site independent smooth coordinate changes or telescoping gauge terms. It need not hold under collective coordinate changes mixing sites. Nonzero entries refute exact nearest-neighbor form in these coordinates, but do not by themselves distinguish longer-range pair interactions from genuine multi-body terms.

Evaluate b=4,5,6 and m=4…10 at t=.17+linspace(-.12,.12,b), Fourier interpolation as in 113. Compare derivative to central difference of envelope force with eps1e-5. 21 cases: max absolute Hessian asymmetry 8.68e-18, max absolute finite-difference discrepancy 1.44e-11. All distant entries tested by max absolute value; ratio below is max non-neighbor / max neighbor, not a ratio of individual corresponding elements. Positive projected Hessians and forward sample increments at tested states.

|m|four Fourier ratio|five Fourier ratio|six Fourier ratio|four local linear ratio|
|--:|--:|--:|--:|--:|
|4|.00197734178|.00499786095|.00634746625|.03078764795|
|5|.01998614580|.02517290240|.02178720476|.02750680495|
|6|.00053105582|.00173088887|.00236046434|.01100396584|
|7|.00596999006|.00888966091|.00705696350|.01003556481|
|8|.00022831280|.00078733269|.00105851667|.00425361116|
|9|.00213050505|.00365958626|.00273395583|.00397846772|
|10|.00010445025|.00039129081|.00052224763|.00177059780|

Four-cell Fourier absolute non-neighbor maxima (m4…10): 2.87929e-5,1.61244e-4,1.81265e-6,1.16095e-5,2.29867e-7,1.27082e-6,3.56800e-8. Even smallest well above finite-difference discrepancy; no interval arithmetic. Strong parity pattern in Fourier ratio. Independent coordinate control uses only two local interpolation nodes per center (piecewise linear interpolation of lift), no Fourier interpolation; avoid integer crossings for selected t and perturbations. Recompute constrained states from K=0 at fixed t. Same exact derivative formula with C''=0 within cells. Four-cell local ratio shown above, decreases approximately monotonically, no pronounced parity pattern. Max absolute finite-difference discrepancy across both interpolation types in localcheck 1.08e-11. Local definition non-smooth at integers, so not a global smooth-map construction. Both definitions exhibit nonzero distant coupling; numerical sizes depend substantially on coordinates. Not evidence for invariant physical parity.

## Consequence and next step

Increasing polynomial degree in a nearest-neighbor G cannot remove non-neighbor Hessian entries. A promising alternative is to use fixed discrete cut indices n_i and retain x_(n_i) itself (or use exact discrete return to a section). At fixed indices the original nearest-neighbor action partitions into independent segments with fixed endpoints; on chosen smooth stationary branches the sum of segment actions is exactly pairwise in retained endpoint values. Segment lengths are discrete and may vary, and stationarity in continuous geometric crossing times is not the same reduction. This is a structural observation, not a completed return map. Alternatively retain crossing slope or add next-nearest couplings and test third mixed derivatives on distinct sites to discriminate pairwise from genuine multibody terms. Before extending criticality calculations, compare coordinate-dependent and exact section-return approaches. No relation to fundamental Planck constant established.

## Reproduction

Actual runs /tmp/klin115, NumPy2.3.5 SciPy1.17.0, float64, deterministic. From scripts/115 run OPENBLAS_NUM_THREADS=1 python odd.py 64 and odd.py 128, hessian.py, localcheck.py; imports 113 via repository-relative path (actual execution used PYTHONPATH=/tmp/klin113). odd.py output FIT and ROW includes first-harmonic errors and checks. hessian.py and localcheck.py output ratios, symmetry and finite difference errors. No new manuscript or literature audit.