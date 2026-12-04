# 171. Physical relevant field: independent Fourier perturbations and rank-one response

2026-12-04. PROVEN finite-period sensitivity equations under nondegenerate stationary branch. NUMERICAL physical response and cancellation test. CONDITIONAL interpretation as a single relevant renormalization field. No new critical parameter search, cycle optimization, manuscript changes or priority claim.

## Derivation

Perturb the standard-map kick by four independent amplitudes a_h: V'(x)=sum_(h=1..4) a_h sin(2pi h x)/(2pi h), base a=(K,0,0,0), K=.804725446277794. All such maps are exact symplectic reversible maps; lifted return pairs remain commuting when perturbed together. On the kind0 reflection orbit x_i=i p/q+u_i modulo integers, the stationary equation is Delta u_i=V'(x_i). For each h, differentiate to obtain
(Delta-K cos(2pi x_i)) u_(i,h)=sin(2pi h x_i)/(2pi h).
The same reflection-reduced tridiagonal operator serves all four right sides. At each iterate v_i=V''(x_i), v_(i,h)=cos(2pi h x_i)-2pi K sin(2pi x_i) u_(i,h). M_i=[[1+v_i,1],[v_i,1]]; differentiated product Jnew=M_i J, Dnew=M_i D+M_(i,h) J. Residue gradient R_h=-tr(D_h)/4. For A=g²/|b|, b=J12, g=x_(p^-1 mod q) in lifted hull, d_h log A=2 u_(idx,h)/g-D_(h,12)/b. These exact finite-branch identities generalize 128; no assumption about eigenmodes or fitting 18.2.

## Physical experiment

Actual local /mnt/data/klin169/spectrum.npz exists and SHA256 matches 170, but not used for new experiment. Use byte-identical 168/finite.py (git blob2c80da1de51d2641848b425f05ef83dcf857902f) orbit solver, q4,17,72,305,1292,5473,23184. Python3.13.5 NumPy2.3.5 SciPy1.17.0, float64 orbit and banded sensitivities, longdouble matrix product. All seven completed. Max tangent residual3.9065972678997696e-15; max determinant error (float64 determinant of accumulated J)2.499101370290191e-9. Signed residue slope ratios at same phase separated by 2 generations:

|q->Q|h1|h2|h3|h4|
|--|--:|--:|--:|--:|
|72->1292|18.2030706360493|18.2013294762541|18.204014034376673|18.217168295521187|
|305->5473|18.19323959986457|18.193329356936385|18.19319092592437|18.19251430371017|
|1292->23184|18.195476390495855|18.195471980861278|18.195478805012982|18.195512243190244|

The four ratios agree to relative spread ~2.21e-6 in last row; this is spread, not error bar. First harmonic delta4=4.265615593381084. For comparison 170 ambient derivative physical candidate18.19458397812156; earlier 128 binary128 R_K values agree with float64 to ~3.3e-7 relative at q23184. The fixed K is a finite-period proxy, not certified Kc. Finite differences independently resolve perturbed stationary orbits at q305,1292 for each harmonic, eps=1e-6 and1e-7. Max relative discrepancies in R and logA at q305 <=4.506e-7 and1.817e-7; q1292 <=9.870e-6 and2.077e-5. Not high-precision error certification for last ratio.

## One-dimensional response and predictive cancellation

Let S_j be 2x4 response matrix for (R_j,log A_j). Stack three consecutive generations, normalize each of six rows to Euclidean unit norm (retain signs), compute singular values. sigma2/sigma1 for windows q4..72,17..305,72..1292,305..5473,1292..23184 respectively .1216020389905444,.10711849835299728,.009084623175441064,.003467983047874257,.0005113186080832423. Last singular values [2.4494894225776975,.001252469522067053,2.7607957430282345e-7,4.411367214540856e-9]. Thus both independent observables become almost parallel as covectors on this four-dimensional physical parameter space, not a test of every function-space perturbation.

At q305 ONLY, choose c_h=R_h/R_1 for h2..4, values [-1.9877852260708222,4.416457360919739,-4.285202552713055]. Perturbations e_h-c_h e_1 cancel residue slope there. Test without refitting at q23184: residual slopes [-.05312531767958717,-.06399468151721521,.9252819462089974] versus R_1=5401.7094155912455; max normalized residual .0001712942839054441. For independent logA slope same perturbations give [-.922178765587887,2.1453987211243657,-4.156801774410269] versus logA_1=5522.181431235161, max normalized residual .0007527463242873761. This predicts leading response cancellation across later generations and another observable; not exact nonlinear critical surface or proof that residual shrinks in absolute norm. q23184 limiting-direction estimate [-1.9877950609792914,4.4164455138030965,-4.28503125842915] for ratios h2..4.

## Interpretation and limitations

If exact commuting/gauge-reduced full-cycle RG has a simple isolated dominant eigenvalue mu and differentiable parameter embedding, and the base orbit is on its local stable manifold with suitable tangent convergence, then leading response to a physical perturbation can factor as amplitude ell(delta a) times the right eigenvector, and observable gradients at fixed phase become proportional to the same covector ell with growth mu. If the stable manifold is codimension one and ell(e1) nonzero, its parameter-space critical surface locally has tangent delta a1=-sum c_h delta a_h. The measured rank-one response and out-of-sample cancellation are evidence for this mechanism, not proof of existence, uniqueness, full physical spectral gap or an exact analytic value of mu. No reason to keep polishing the previous bronze cycle for this question. Next finite task: independently solve nonlinear critical residue crossing in one higher harmonic direction with and without the predicted compensating first-harmonic shift; test whether predicted local critical surface works at finite amplitudes, then decide whether to stop. No claim about fundamental hbar.

## Reproduction

Scripts response.py/check.py, exact executed blobs 9c969e03affb20735c6982ca894b72c6c82cf853 and f3105e056907d6ad73b7d9c78aa19e81a8f89b. OPENBLAS_NUM_THREADS=1 PYTHONPATH=<repo>/research/scripts/168 python response.py > response.log; same for check.py > check.log, in scripts/171. All numerical results in archive specified by checkpoints/171/manifest.json, rematerialized and byte-verified, archive and extracted logs. These are cheap deterministic calculations, no new optimized state or expensive caches needed.
