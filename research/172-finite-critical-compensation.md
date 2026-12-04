# 172. Finite-amplitude critical-crossing compensation

2026-12-04. NUMERICAL. Continuation of 171. PROVEN conditional local implicit-function statement: for smooth finite-period branches and nonzero d_K F with F=R_Q-R_q, the crossing K(a) satisfies K'=-F_a/F_K and K''=-(F_aa+2 F_aK K'+F_KK K'^2)/F_K. This does not imply an irrational critical curve. No manuscript edits, no new cycle optimization.

Use standard-map kick K sin(2pi x)/(2pi)+a sin(4pi x)/(4pi). All returns come from one exact reversible symplectic map. For each same-phase pair (72,1292),(305,5473),(1292,23184), find separate baseline K(0) by solving signed residue equality on kind0 symmetry branch, then continuation for a=±1e-6,±1e-5,±1e-4,±1e-3 in steps <=1e-4, using prediction from 171 C=1.9877852260708222 solely to center brackets. Solve each crossing independently by Brent, xtol5e-15 (NOT achieved parameter accuracy). Banded Newton max60 iterations, 25 halvings, residual threshold3e-15, check full residual and positive ordered hull gaps. Float64 orbits/trig, longdouble monodromy accumulation. All 24 crossings completed. Max absolute reported crossing residual 8.872781305513389e-7, max full stationary residual1.878435585670504e-16, min ordered hull gap4.005427046371857e-6, max determinant error5.332367436494678e-9. The last-pair numerical noise limits small-amplitude curvature estimates. Baseline offsets are finite-size drift, do not use one common K0 for the three pairs. Uncompensated and compensated controls are solved from the fitted orbit seed at each amplitude, not guaranteed same continued branch far from crossing.

|q,Q|K(0)|K(-.001)|K(+.001)|central second derivative at .001|
|--|--:|--:|--:|--:|
|72,1292|.804725164419154|.8027393963743883|.8067149610438612|4.028579941639521|
|305,5473|.8047254600330985|.8027396820189733|.8067152672357092|4.029188485299429|
|1292,23184|.8047254451044544|.8027396677759335|.8067152517594529|4.0293264775836946|

Fit quadratic coefficient ONLY from symmetric pair ±.0001 at q72,Q1292: B=(K(+a)+K(-a)-2K(0))/(2a²)=2.0142839063375106. Retain prior C from 171, no refit. At ±.001 predict K(0)+Ca+Ba², using each pair's independent baseline. Absolute signed errors linear then quadratic:
|q,Q|a|linear|quadratic|
|--|--:|--:|--:|
|72,1292|-.001|2.0171813051028664e-6|2.8973987653557742e-9|
|72,1292|+.001|2.011398636425632e-6|-2.8852699118786518e-9|
|305,5473|-.001|2.007211945542764e-6|-7.071960794746701e-9|
|305,5473|+.001|2.021976539867687e-6|7.692633530176352e-9|
|1292,23184|-.001|2.0078975498938334e-6|-6.3863564436772435e-9|
|1292,23184|+.001|2.021428927689861e-6|7.145021352350511e-9|

This is an out-of-sample parameter prediction (comparison to independently solved crossings), NOT a separately evaluated quadratic compensated residue. No exact analytic curvature claimed. Longest pair at a=±.0001: uncompensated signed crossing residuals +65.34451742338221,-.1284771074951449; linear compensation -.00012682731051286145,-.00014124223558217852. At -.001 the uncompensated orbit solve loses hull ordering for both longer pairs; at +.001 for longest pair raw crossing mismatch -.006574372562750827 is smaller than linear-compensated -.010021901506478165, but far from critical and no branch identity certified. Do not infer uniform superiority from residual comparison or failure implies breakup. Linear parameter prediction remains close to selected local crossing. Small-amplitude values (especially 1e-6 at large q) show numerical cancellation; do not fit curvature there. All raw results retained in verified Library snapshots (manifest). No expensive state; regenerate with exact script. The local surface is a finite-period proxy; convergence and codimension one in full physical space remain open. This completes the proposed finite diagnostic, no reason to endlessly refine.
