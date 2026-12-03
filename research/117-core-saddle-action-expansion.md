# 117. Nonlinear core–saddle–core action and controlled local expansion

2026-12-03. Continuation of 116. PROVEN: local analytic expansion of stationary central action for fixed K>0,T, orders 4,6,8,10 of successive remainders, explicit Green matrix; exact symplecticity of the approximate generating map on regular branches. NUMERICAL: 356 reference endpoint cases, 4748 hybrid comparisons plus 356 higher-order comparisons; 20 high-precision central checks. OPEN: uniform combined K→0,T→∞ bounds, global branch domains, critical orbits and renormalization of approximations, physical lens/wedge. No manuscript changes.

## Symmetric gauge and decomposition

Write U(x)=K(1-cos(2πx))/(4π²). Use symmetric one-step action Ls(a,b)=(b-a)²/2+[U(a)+U(b)]/2; original L differs by [U(a)-U(b)]/2, a telescoping endpoint gauge. Fix a segment N, retain l exact nonlinear steps on each side, T=N-2l≥2 central steps. Work in deviations from the intermediate integer saddle (integer 1 for the normalized endpoint cases). Compose by stationary elimination of core coordinates and both joins; exact central action would yield exact G_N on its branch. In approximation, keep endpoint potential halves exact in the central action and the core bonds exact, so join potential is counted once. Undo gauge at outside endpoints when comparing to original 116.

For e=(a,b)^T central deviations, h=acosh(1+K/2), internal linear path u0=P e with P_j1=sinh((T-j)h)/sinh(Th), P_j2=sinh(jh)/sinh(Th), j=1…T-1. Symmetric linear action is e^T Q e/2 with Q=sinh(h)[[coth(Th),-csch(Th)],[-csch(Th),coth(Th)]]. H0=tridiag(-1,2+K,-1) internal positive Hessian. Exact inverse for i≤j:
(H0^-1)_ij=sinh(ih)sinh((T-j)h)/(sinh(h)sinh(Th)), symmetric for i>j. Follows by the homogeneous recurrence off the diagonal, zero endpoints and unit source jump. Code uses numerical linear solve, not this closed formula.

D(x)=U(x)-K x²/2. Set W0=e^T Q e/2+[D(a)+D(b)]/2 (exact endpoint halves). Internal correction D0=sum D(u0_j), f_j=D'(u0_j), B=diag(D''(u0)), r=H0^-1 f. Approximations:
lin W0;
quartic W0-K(2π)² sum u0_j^4/24;
defect W1=W0+D0;
relax W2=W1-f^T r/2;
higher W3=W2+r^T B r/2.
These contain no fitted coefficients. At fixed K,T and ||e||≤epsilon→0, analytic implicit function theorem applies at the origin because H0 positive definite. u0=O(epsilon), f=O(epsilon³), B=O(epsilon²), D'''=O(epsilon). Internal shift w solves H0 w+f+B w+O(epsilon ||w||²+||w||³)=0; hence w=-r+H0^-1 B r+O(epsilon^7). Substitute into W=W0+D0+f^T w+w^T H0 w/2+w^T B w/2+O(epsilon ||w||³+||w||⁴). Completing the square yields W=W3+O(epsilon^10). Accordingly remainders for W0,W1,W2,W3 are O(epsilon^4),O(epsilon^6),O(epsilon^8),O(epsilon^10). Quartic version also O(epsilon^6). Analyticity gives derivative orders reduced by one and two. Constants may depend on K,T, and core elimination may amplify error; no uniform estimate for full nonlinear return map or critical parameters. Gradient/Hessian of approximated action calculated before elimination, Schur complement after elimination; by 116 regular G_ab≠0 defines a canonical map with determinant1, irrespective of approximation order.

## Central expansion precision test

orders.py, mpmath 70 dps, K=.45,.8, T=4,8, endpoints (-.7 epsilon,epsilon), epsilon=.1,.05,.025,.0125,.00625. Independent exact nonlinear stationary root, tolerance1e-62, max30 steps. 20 cases. For K=.45,T=4:
|epsilon|abs error W0|W1|W2|W3|
|--:|--:|--:|--:|--:|
|.1|3.06728178e-6|1.53917570e-8|1.29298059e-10|1.37214147e-12|
|.05|1.91321257e-7|2.40343879e-10|5.06372734e-13|1.34907143e-15|
|.025|1.19515963e-8|3.75477770e-12|1.97928960e-15|1.31967750e-18|
|.0125|7.46881356e-10|5.86660753e-14|7.73284118e-18|1.28929112e-21|
|.00625|4.66786254e-11|9.16648340e-16|3.02076229e-20|1.25920608e-24|
Last halving log2 error ratios across four (K,T) choices: W0 4.0000451–4.0000877; W1 6.0000143–6.0000849; W2 7.9999421–8.0000397; W3 9.9998479–9.9999689. No interval certification.

## Hybrid endpoint experiment

At K references of 108 for m4…10, extract endpoint samples from both early rational periods and both reflection branches, threshold .5 (116 orbit and partition). Sort per N=m,m+1, take every max(1,len//16)-th pair, append nine independent grid pairs a=.50,.65,.80; b=1.50,1.65,1.80. Reference solver exact nonlinear stationary segment of 116, accept only positive forward increments; 356 accepted cases counting any repeats. Grid cases are monotone segment tests, not certified first-return domain samples. Use only endpoints and N for each hybrid. l=0,…,min(3,floor((N-2)/2)), four modes; solve core stationarity with hyperbolic seed, damped Newton tol2e-14, max50 steps, max25 halvings. 4748 comparisons, all reference cases for each mode/l. Higher mode at largest l only, another 356 comparisons, all successful. Central first/second derivative check of W3 at e=(-.12,.17), 7 K × T=2,3,4,8, centered differences1e-5: max abs errors4.01149e-11,2.12023e-10. Float64, deterministic. No global accuracy bound.

Maximum relative error |G_ab^approx/G_ab^exact-1| for largest l in each case:
|m|N|l|lin|quartic|defect|relax|higher|
|--:|--:|--:|--:|--:|--:|--:|--:|
|4|4|1|.29629716|.06079486|.08539050|.02405578|.00685701|
|4|5|1|.47419499|.19931250|.24073276|.11976137|.05872607|
|5|5|1|.48482363|.20768191|.25425748|.13049150|.06590162|
|5|6|2|.136191|.009101|.014182|.001532|.00017413|
|6|6|2|.162431|.011949|.019511|.002378|.00030368|
|6|7|2|.242386|.033150|.046273|.008684|.00168520|
|7|7|2|.282612|.043905|.062459|.013216|.00286355|
|7|8|3|.051264|.001084|.001924|.000080|.00000352622|
|8|8|3|.066717|.001595|.003009|.000148|.00000777712|
|8|9|3|.093024|.004055|.006192|.000447|.0000341330|
|9|9|3|.117876|.005957|.009364|.000790|.0000706318|
|9|10|3|.137557|.008821|.013032|.001295|.0001357874|
|10|10|3|.16892775|.01257604|.01894799|.00217611|.0002627522|
|10|11|3|.18430294|.01542194|.02259023|.00281280|.0003673564|

At largest l, max action error across all cases falls from .00285385 (lin) to .000174133 (relax), to .0000571781 (higher); max gradient error .0339207→.00417423→.00168622. For m10,N11: W3 max abs action error4.46024e-8, max gradient2.15979e-6, max Hessian1.1219977e-4; G_ab relative max0.03674%. For m7,N8: W3 mixed error0.0003526%. No monotonic decrease versus metallic index expected since l capped at3 and central intervals and K differ. Low m/N segments too short for a broad small-amplitude central domain: W3 worst mixed error6.59% (m5,N5), central join deviations up to .5371. Quartic-only sometimes beats full defect-only due to cancellation, not evidence of better asymptotic order. Higher mode improves max G_ab error across all 14 groups relative to relax mode. This is a local derivative test, NOT a critical crossing or proof of preservation of tiny action gaps. In particular a small relative mixed derivative error can be large compared with exponentially small pinning barriers. Core work not reduced to a closed universal formula. For shorter segments exact segment action is preferable; no performance benchmark and no evidence of net speedup.

## Reproduction

Actual scripts /tmp/klin117; Python3.13.5, NumPy2.3.5, SciPy1.17.0, mpmath (70 dps), use prior 116 tail.py. OPENBLAS_NUM_THREADS=1 python core.py > out.log; python orders.py > orders.log; OPENBLAS_NUM_THREADS=1 python higher.py > higher.log. Source blobs checked against git hash-object: core af4f52c9676ff688571e26ee021d84da21cd968b, orders a01b27b1e8b22500de4bbe28f62ad5ca50757bb6, higher 8cbd6da06f20cdd1c5d65c48db2679da2afe6398. core.py has local path fallback for previous experiment; repo-relative path provided. No new critical values, literature novelty claim or Planck constant inference. Next: verify complete action-gap and residue sensitivity using exact segment actions, derive composition recursion of two metallic branches with coordinate rescaling, and compare with actual wedge/lens maps. Avoid indefinite Taylor-order escalation before testing dynamical relevance.
