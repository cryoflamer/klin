# 119. Full symmetry cycles and the geometric scale of critical action gaps

2026-12-03. Continuation of 118. PROVEN: parity recurrence periods and local identity between constrained-period action curvature and residue; conditional normalized-action relation. NUMERICAL: binary128 full-cycle comparison on both reflection branches, all seven classes m4…10, periods up to 104030. CONJECTURE: critical geometric area scaling equals action scaling in the limit of complete symmetry cycles. OPEN: existence/convergence of normalized critical action profile and map pair, gauge-independent scale, RG eigenvalues, physical billiard transfer. Manuscript unchanged.

## 1. Full-cycle diagnostic

Use the standard map and half-orbit reflection branches of 108 and stored decimal final crossing estimates K (not exact irrational critical values). Label convergents p0=0,q0=1,p1=1,q1=m. For even m the denominator parity recurrence has period 2 (1,0,...); for odd m period 3 (1,1,0,...). The pair (p,q) modulo 2 repeats with the same period, although this arithmetic fact alone is not a proof of a dynamical RG cycle. Compare generations separated by c=2 (even m), c=3 (odd m).

Solve both branches using binary128 Thomas Newton with max80 iterations, max30 halvings, residual target2e-32. At q=m continue from K=0 in 201 steps. At higher generations seed by periodic piecewise-linear interpolation of the previous displacement hull in rational phase. Use phase offset 0 for kind0, 1/2 for kind1 odd q, p/(2q) for kind1 even q, identical to 108. For kind0, ordered phase grid includes zero; g0 is right neighbor displacement from x=0, b0=(DF^q)_12 at that node. For kind1, phase grid is shifted by half a grid step; choose first positive-phase grid node near zero as anchor, g1 is central gap crossing x=0 between the last and first hull nodes. Evaluate b1 at the first node by cyclically starting the product there. This is a different chart on kind1, not an assertion that g0 and g1 are the same observable. Define A_i=g_i²/|b_i|, w=|W0-W1| with common q(p/q)^2/2 removed as 108. No fit to w or residues in geometric normalization. A_i is the determinant of a diagonal chart, not physical lobe area. For each branch compute exponents eta_A=log(A_i(j)/A_i(j+c))/(c log M), eta_W similarly for w. Compare at SAME K and SAME generations. 

Initial pure hull interpolation failed at m4 q23184 (damping) and m10 q10301 (iteration limit). Recover by independent float64 continuation from K=0 with max step .005 (halve on failure, restore ×1.5 after successful step; min step1e-9), projected symmetry Newton tol2e-13, max80, max25 halvings. Generate seeds for m4 q23184,98209 and m10 q10301,104030; then binary128 polish. The first parallel seed run for the largest q timed out after m10 kind0, finished m10 kind1 separately. No failed result used. Final all generations q≤110000 completed: 41 pairs, 82 full cycles, 1119572 component states (excludes intermediate Newton/continuation). Max full residual 1.5563921363e-32, min ordered hull gap 3.2347687380e-8, max monodromy determinant error 2.7119860845e-19. Both branches opposite residue signs at every pair. Not global minimizer classification or interval certification. All arithmetic in final solver binary128, summary ratios computed in float64 from output. This is not a new critical K search. Larger q than 108 for m4,5,6 at previous fixed K need not be closer to irrational criticality; relevant field drift visible in residues.

## 2. Results

Latest complete-cycle endpoints at each m:
|m|q start|q end|eta_W|eta_A kind0|eta_A kind1|w/A0 at end|w/A1 at end|
|--:|--:|--:|--:|--:|--:|--:|--:|
|4|5473|98209|3.133255439|3.133267700|3.133261654|.039417831|.035051112|
|5|701|98145|3.185297746|3.185252526|3.185284688|.030563427|.030937238|
|6|1405|53353|3.243776802|3.243852939|3.243815056|.031964267|.027939179|
|7|50|18200|3.306476596|3.306042386|3.306377764|.019583120|.032017887|
|8|528|34840|3.370641228|3.370681997|3.370651858|.018211596|.028956669|
|9|82|61992|3.435810884|3.435584159|3.435781744|.017284804|.026264617|
|10|1020|104030|3.500433302|3.500448899|3.500436029|.016267352|.024154641|

Max absolute eta differences .00043421 kind0, .00009884 kind1. Normalized gap w/A_i varies over full cycle by max relative .00255733 (m7 kind0), .00058266 (m7 kind1). In contrast at m4 earlier adjacent generation j5→6: eta_W=3.13324648, eta_A0=3.50349043, eta_A1=2.91302164. At m5 last adjacent j6→7: 3.18530572,3.09365383,3.18242258. Thus full-cycle matching removes almost all apparent discrepancies, including odd m. It does not prove a true dynamical fixed point or cycle. The use of same q pairs in this comparison is essential. All data inherit 108 K rounded to printed digits, not the original full precision; difference from 108 action ratios at other generations expected.

For kind0 define positive geometric mean compression factors alpha=(g_j/g_(j+c))^(1/c), beta=[(g_j/|b_j|)/(g_(j+c)/|b_(j+c)|)]^(1/c). Product exactly equals (A_j/A_(j+c))^(1/c) by definition, but comparing to independent w ratio is nontrivial:
|m|alpha|beta|alpha beta|Lambda_W=(w_j/w_(j+c))^(1/c)|alpha beta/Lambda_W-1|
|--:|--:|--:|--:|--:|--:|
|4|4.66993072|19.73023377|92.13882483|92.13719390|.0000177011|
|5|6.54616712|29.01948391|189.96639154|189.98054210|-.0000744843|
|6|7.02940827|51.86635745|364.58980222|364.53932773|.0001384610|
|7|10.09715601|65.79220710|664.31417921|664.88143607|-.0008531699|
|8|9.74803001|119.52728328|1165.15554392|1165.05604598|.0000854019|
|9|14.64659502|135.12389556|1979.10497521|1980.09658513|-.0005007887|
|10|12.92410428|253.52897850|3276.63495595|3276.51677647|.0000360686|

Max relative discrepancy .08532%. The individual chart factors depend on anchor, normalization, and parity; their nonmonotonic behavior must not be assigned invariant meaning. Comparison of both branch chart products is much stronger than previous single-branch diagnostic, still numerical evidence rather than theorem. No new delta estimates.

## 3. Analytic bridge to constrained action

Let G_q(a,b) be the regular stationary segment action of 116, q original iterates, and P_q(x)=G_q(x,x+p). Stationary periodic orbits correspond to P'_q=0 (matching momenta). If G_ab=C≠0, the canonical Jacobian J has b=J12=-1/C, trace=-(G_aa+G_bb)/C. Therefore exactly on this branch
P''_q=G_aa+2G_ab+G_bb=(trace J-2)/J12=-4R/b.
This uses the q-step map at the anchored orbit, without approximation; for nonperiodic constrained solutions trace still defines a local trace diagnostic but not a periodic stability residue. Let g>0 be the chart horizontal scale, A=g²/|b| with b evaluated at the anchor x0. Define normalized constrained action P_hat(X)=[P_q(x0+gX)-P_q(x0)]/A. At anchor X=0, P_hat''(0)=-4 R sign(b). Thus the normalization has finite nonzero curvature if R remains finite nonzero. If a common smooth constrained stationary branch connects the two symmetry extrema, write the second extremum as x1=x0+g L. Then
w/A=|P_hat(L)-P_hat(0)|=| integral_0^L (L-X) P_hat''(X) dX |,
using P_hat'(0)=0. This conditional identity explains why convergence of normalized profile with nonzero gap would imply equality of area and action scaling. Existence of a common regular branch over this interval, normalized function convergence and nonzero limiting gap are NOT proved or tested here. Local curvature alone cannot determine the entire action barrier. This is a concrete next test, more direct than arbitrarily increasing Taylor order. No Planck constant inference.

## 4. Reproduction

Actual directory /tmp/klin119, GCC14.2.0 libquadmath, NumPy2.3.5 SciPy1.17.0, deterministic. Scripts 119/scale.cpp (blob 082028b680c82bb4efdcc3196e8cf1883333d6eb), seed.py (d8def8ad669901b51396d7cf5cad5931fbcbb9cd) match git hash-object of executed files. Commands from script directory:
g++ -O2 scale.cpp -lquadmath -o scale
OPENBLAS_NUM_THREADS=1 python seed.py 4 5473 23184
OPENBLAS_NUM_THREADS=1 python seed.py 4 23184 98209
OPENBLAS_NUM_THREADS=1 python seed.py 10 1020 10301
OPENBLAS_NUM_THREADS=1 python seed.py 10 10301 104030
for m in 4 5 6 7 8 9 10; do ./scale "$m" 110000 > m$m.log; done
Output columns m,generation,p,q,w then R,b,g,A,residual,order,det_error for branch0 then branch1. Last two/three generation spacing as above; alpha,beta computed from branch0 g,b. All raw summary tables computed from actual logs; no new literature audit. Next: compute normalized constrained period-action profiles between two extrema using fixed endpoints and regularity checks; test shape convergence over full cycles and same-generation action barrier. Only then claim possible nonlinear RG fixed profile and pursue eigenvalues. Transfer to physical wedge/lens remains open.
