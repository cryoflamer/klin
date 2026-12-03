# 135. Fourth metallic invariant curve in the physical gravitational wedge

2026-12-03. Continuation of 134, 91. NUMERICAL: central fourth-metallic invariant-curve continuation with positive physical margins. OPEN: true critical parameter, periodic orbit scaling, universality. No manuscript changes.

Use exact symmetric reduced alternating-wall map from papers/01-gravitational-wedge/en/main.tex, eqs nonlinear-coordinates and exact-local-map. Canonical P=xi+xi²/2, Y=eta, t=sqrt(1+2P)-1+Y; P'=k(t+t²/2)-P, Y'=sqrt(1+2P')-1-t. k=c²-c, c=cos(2alpha), alpha in (pi/4,pi/2). Each reduced step represents a physical collision with mirror identification, not a return to the original wall. Rotation -rho with rho=sqrt(5)-2; central linear frequency magnitude acos(k-1)/(2pi), target linear k=1.0874257247169605. Independent physical margins: d*=2/(2-c), d=d*(1+2P), v_t=-sqrt(d*)Y tan(alpha), height h=1-(d+v_t²)/2, v_x=v_t cos(alpha)-sqrt(d)sin(alpha), v_y=v_t sin(alpha)+sqrt(d)cos(alpha). Same-wall time T1=2sqrt(d)/cos(alpha); other-wall time T2=[b+sqrt(b²+4cos²(alpha)h)]/cos(alpha), b=sin(alpha)v_x+cos(alpha)v_y. Require h>0, min(T2,T1-T2)>0, -v_x>0. Reject negative radicands.

Scan 34 k values .92 through1.25, 34 radii .002 to .65 geometrically spaced in determinant-one linear elliptic metric, 1024 reduced steps, reject physically invalid samples. For k=1.09 the target is bracketed; radius from Brent using8192 steps on [.002,.2] is .10805794890256146. Fit 65 Fourier coefficients to4096-point trajectory using phase -rho*j, Newton collocation N65,129 with phase constraint and scalar normal counterterm, max20 iterations, residual tol2e-13. Continue k by .002. Independently test 8N shifted nodes (shift .37/(8N)), report max invariance defect and physical margins. N129 continuation fails Newton at1.178; refine selected points N257,513. Continue N513 by .00025 from1.176 to1.182. All tested samples on these curves physical; increasingly inaccurate collocation approximations not accepted invariant curves.
|k|N|off-grid defect|area abs integral P dY|min height|min flight margin|min -vx|
|--:|--:|--:|--:|--:|--:|--:|
|1.166|513|3.44169e-15|.5559270659205781|.1701991421|.1134381240|.1560712227|
|1.170|513|9.89847e-13|.5735472272119236|.1576107047|.1039230927|.1422848893|
|1.172|513|3.49098e-11|.5822591423223696|.1513901547|.0993089596|.1354820051|
|1.174|513|2.08215e-9|.5909163101962447|.1451960794|.0947856102|.1287171731|
|1.176|513|3.56618e-8|.5995269587964126|.1389815538|.0903474093|.1219694209|
|1.178|513|2.00946e-7|.6080988804976576|.1327077701|.0859602100|.1152125239|
|1.180|513|1.85652e-6|.6166366849696248|.1263758037|.0814545231|.1084121101|
|1.182|513|1.73603e-5|.6251342777071378|.1200087139|.0769387081|.1015165933|
This is promising because loss of off-grid accuracy occurs away from sampled vertex and same-wall thresholds, unlike silver continuation of 91. Not a proof of breakup, not a bracket on critical k. Need periodic residues and high-resolution comparisons. No satellite search necessary yet.

Reproduction: local /tmp/klin135, NumPy2.3.5 SciPy1.17.0 Numba0.65.1, float64, deterministic. search.py blob40239f64849a1378bd7951805bafc2bbb669a1f9, curve.py blob1cb5faa7dcad862e982dfc2e8bd249a06ef29633, exact executed hashes. Run OPENBLAS_NUM_THREADS=1 python search.py; python curve.py with same environment. For refinement from curve import *, for k in [1.166,1.17,1.172,1.174,1.176] call z=curve(k,257,np.load('c%.6f.npy'%k)); z=curve(k,513,z); np.save('fine%.6f.npy'%k,z). Load fine1.176000.npy; for k in np.arange(1.17625,1.18201,.00025) call z=curve(k,513,z); np.save('fine%.6f.npy'%k,z). No interval certification.
