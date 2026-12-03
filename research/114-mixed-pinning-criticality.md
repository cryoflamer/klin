# 114. Mixed pinning criticality and a gauge constraint on odd corrections

2026-12-03. Continuation of 113. PROVEN: mixed bond derivatives and odd-amplitude coboundary identity. VERIFIED: symbolic differentiation, independent reconstruction of 113 coefficients. NUMERICAL: 14 finite-period amplitude crossings, two physical-K crossings at m4; both in the geometric crossing coordinate of 113. OPEN: higher-period limits, accurate action scaling, odd-spacing and multibody couplings, physical lens/wedge. Manuscript unchanged.

## Model and method
G(x,y)=V(d)+(L/2) sum_{n=1,2} A_n(d)[cos(2πnx)+cos(2πny)]+L b B(d) cos[π(x+y)], d=y-x, B=b2(d-m)^2+b4(d-m)^4. b=0/1 toggles mixed pinning. L=1 is physical amplitude. Signed A_n and V reconstructed in the geometric crossing phase of 113 using 64 nodes per one-cell profile, log cubic spline on d=m-1,...,m+6 and q32 mean reference. Recomputed two-cell actions at a=0,.025,.05,.25 at each K; fit at .025,.05 reproduces the recorded 113 b2,b4 (printed fits agree at displayed precision), but the amplitude-crossing experiment uses the recorded coefficients, not refitted ones. Important: for midpoint cosine use the full lifted bond y=x+d, never the wrapped next phase alone (would introduce parity errors). This geometric base differs from the collective mean-coordinate model of 112. No fit to residues or critical K.

Let C=cos[π(x+y)], S=sin[π(x+y)]. For the mixed term (L b absorbed into B), additions G1=-B'C-πBS, G2=B'C-πBS, G11=(B''-π²B)C+2πB'S, G22=(B''-π²B)C-2πB'S, G12=(-B''-π²B)C. All five identities verified with SymPy (simplified differences zero). Canonical Jacobian as in 112; local regular twist required.

Two reflection branches at p/q=m/(m²+1), P/Q=(m²+1)/(m³+2m), use full lifted spacing m+p/q+u_(i+1)-u_i. Projected cyclic Newton target2e-16, max50 iterations, max25 halvings; continuation from L=0 to1.5 with .01 steps for m4–9, .025 for m10. First nontrivial sign crossing with max positive R>.02, Brent xtol2e-12. Full gradient checked and G12<0 required. Orbit and spline data float64, monodromy product numpy.longdouble, not binary128. Independent action gaps from longdouble summation of float64 bond values, susceptible to cancellation. Delta_R central slope ratio at L±1e-5.

## Amplitude crossings
|m|L b=0|L b=1|positive R b=1 (short q)|delta_R b=0|delta_R b=1|
|--:|--:|--:|--:|--:|--:|
|4|1.396549991631|.897794735630|.1791160693|4.268375914|4.262420808|
|5|1.225297388432|.927041224780|.1596317035|5.160865017|5.159772194|
|6|1.155243952086|.965729603674|.1435431917|6.002333698|6.002102475|
|7|1.096574863271|.972880083241|.1302824487|6.780432259|6.780513766|
|8|1.069721444679|.985277731904|.1192466492|7.494490308|7.494489125|
|9|1.047201673993|.987975317182|.1099563116|8.147866647|8.148377726|
|10|1.035704115282|.992718975258|.1020647547|8.748472619|8.749681212|

All seven improve distance from L=1 but overshoot it. At m4 error falls from39.655% to10.221%, at m10 from3.570% to.7281%. Max full gradient at final crossings 3.82e-17, min ordered hull gap 3.1791e-5, all opposite-sign residue branches, all sampled bonds G12<0. Largest positive-residue crossing mismatch ~1.21e-7 (m10 base); do not infer precision from Brent xtol. 14 crossings, 56 stationary cycles at crossings, plus perturbations/continuation. 7*13=91 reconstructed phase profiles of64 nodes. No proof of global minimizing/minimax branches or irrational criticality. Both delta_R versions remain close to stored 108 standard-map slopes (corrected differences <.074%); improvement of slope agreement is not systematic. In particular geometric base m4 closer in delta_R than mixed. Comparison across different generations, not limiting equality. 112's mean-phase base had much better amplitude agreement than either geometric version; not an apples-to-apples correction to 112.

Action ratio Lambda (short/long gap) exploratory only:
|m|b=0|b=1|
|--:|--:|--:|
|4|92.5021|92.0617|
|5|190.0716|189.9356|
|6|364.7471|364.5059|
|7|664.5155|664.4719|
|8|1165.5413|1162.3638|
|9|1973.5833|1965.1742|
|10|3359.6282|3465.6065|
At m10 long-period gap ~1.7e-16, so input rounding/cancellation dominates significance. Do not interpret apparent departure from 108 as physical; need higher-precision evaluation and independent sensitivity check. Nu_R=ln Lambda/ln delta_R is not independently established flux exponent. No credible precision claim for high-class Lambda/nu in this checkpoint.

## Physical K prediction at L=1 (m4)
At every trial K independently rebuild profiles and determine b2,b4 from two small-offset actions, never fit to critical K. Same periods17,72. Bracket informed by previous values. Base coarse continuation .025, bracket [K_ref,K_ref+.09], gave K=.885156733513382, R=.176457365547, mismatch2.37e-13. Mixed first attempt .025, bracket [K_ref-.06,K_ref] failed damping q72 at L=.975. Retried .01 with bracket [K_ref-.045,K_ref-.01], gave K=.7780912258662658, R=.179196347882 and .179196357319, mismatch9.44e-9. Nearby evaluated K=.7780912253662654 gave opposite sign mismatch -1.35e-8. Compare SAME original standard-map periods crossing .804764735755973 (108): signed errors +9.9895%, -3.31445%. Both are finite-period crossing estimates; the mixed model improves geometric base, but 112 mean-phase predictions (.8072852,.8028047) were closer. No other m physical-K roots computed. Nontrivial crossing at m4 supports the diagnostic but not proof of correct reduction.

## Odd correction: exact gauge ambiguity
A two-cell array d=m±z has equal midpoint phases modulo1 (centers differ in their midpoint by integer m). It identifies only even part of B around m; critical arrays have mean m+rho, mostly d>m, so this gap matters. HOWEVER one cannot identify the linear odd term independently by action fitting. Identity:
2 sin(πd) cos[π(x+y)] = sin(2πy)-sin(2πx).
Adding a constant multiple to G is a discrete coboundary F(y)-F(x), telescopes on integer-winding cycles, does not change stationarity or residues (canonical momentum shift p→p+F'(x)). Verified trigonometric identity symbolically. For integer m, sinπ(d-m)=(-1)^m sinπd. An odd expansion B_odd(z)=b1 z+b3 z³+... is equivalent modulo gauge to B_odd(z)-(b1/π)sinπz = (b3+π²b1/6)z³+O(z⁵). This gauge choice does not assert cubic truncation accuracy. The first independent odd local coefficient is cubic, not linear. Three-cell arrays with spacings m+a,m+a,m-2a can resolve odd terms after gauge fixing, provided multibody couplings are separately assessed. Next: fit odd gauge-fixed cubic with multiple three-cell configurations, hold out further arrays and compare physical K, not criticality fitting. Coordinate dependence and many-body terms remain important.

## Reproduction
Actually executed in /tmp/klin114, Python float64 NumPy2.3.5 SciPy1.17.0, deterministic; symbolic SymPy. Initial run test.py m4…10 timed out after m10 profiles, completed m4–9; m10 rerun with .025 scan. Preserved scripts/114/test.py combines those two executed versions by selecting scan step based on m. OPENBLAS_NUM_THREADS=1 python test.py 4 5 6 7 8 9 10. Physical script combines coarse and fine executions; python physical.py 4 (base success, mixed fail), python physical.py 4 --fine (mixed success). No interval certification or independent critical solver, no high-precision action evaluation, no connection to Planck constant established.
