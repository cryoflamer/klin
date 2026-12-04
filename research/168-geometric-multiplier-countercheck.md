# 168. Geometric multiplier conjecture: close scale match and full-cocycle countercheck

2026-12-04. PROVEN algebraic reduction of 167 for commuting m4 pair. NUMERICAL finite-generation controls, not continuum certification. The direct identification of large ambient eigenvalue with inverse vertical scale remains CONJECTURE. No bronze refinement or manuscript edits.

## Independent recorded scale comparison

Read historical 136 and 134 (no m4 coefficient checkpoints found in available /tmp or /mnt/data). For wedge n56 r1=.18952255975439516,r2=.24193779712047306,t1=.09772587072754475,t2=.026285924903918793, mu=389.2971695941. For lens n56 r1=.18952464808444286,r2=.241938600359948,t1=.09772479653612866,t2=.026286327444729293, mu=389.291212346927. Wedge t product .0025688148991143173, inverse389.28456867202954, signed relative difference -3.2368388610759524e-5. Lens product .002568826001218225, inverse389.2828862389924, signed relative difference -2.1387865100863657e-5. No scale fit. The ratios are striking but alone cannot identify the eigenvalue: the embedding in 167 includes return maps.

## Exact full-cocycle reduction

For m=4 l=r=2, E_j=A_j^-2 D_j. On commuting branches D0 A1 D0^-1=A0^4 B0. Thus P=E0 E1=A0^-10 B0^-2 D0 D1. More generally even m with l=m/2, exponent vector is (-l(m+1),-l). For lifted iterates A=T^-p F^q and B=T^-p_prev F^q_prev, the m4 group word is T^k F^-N, N=10q+2q_prev, k=10p+2p_prev. With affine physical chart C_j(X,P)=(g_j X,y_j+s_j P), D0 D1=C_j^-1 C_(j+2). Hence in affine charts the fixed-point equation for z=(X,P) is F^N C_j(z)=T^k C_(j+2)(z), and D P(z)=diag(g_j,s_j)^-1 [DF^N(C_j(z))]^-1 diag(g_(j+2),s_(j+2)). Determinant is exactly g_(j+2)s_(j+2)/(g_j s_j). Individual eigenvalues need not equal the diagonal scale ratios. This affine-chart diagnostic is not the gauge-normalized exact critical cycle: the final axis gauge can differ at finite generations. At an exact cycle equal common gauge would conjugate the embedding. A fixed point in the affine control is not necessarily in the common stationary-generator branch domain. Do not infer exact transverse spectrum from these finite controls.

## Numerical control, standard map

Independent float64 orbit continuation at fixed K=.804725446277794 (119 value; no critical retuning). Half-reflection kind0, q=4,17,72,305,1292,5473; banded Newton, residual target3e-15, maximum80 iterations, 30 halvings; 201 K steps for q4 and periodic hull interpolation at later q. g positive neighbor, s=g/|J12|, y=p/q+u1. Symmetric kick chart v=y+K sin(2pi x)/(4pi), exact conjugate to standard map, so J12 at anchor unchanged. Direct forward F^N with integer winding counter and analytic product Jacobian, root with analytic derivative in fixed normalized box; 49 initial guesses per case, tol1e-9, accept residual<1e-6 and max absolute coordinate<1, deduplicate1e-4. This is a finite scan not exhaustive. Results:
|q to q+2|1/(s_new/s_old)|eigenvalues of DP|reciprocals|
|--|--:|--|--|
|17 to 305|389.2802484617867|-.025398670148564,-.0046284590728571|-39.37214012193234,-216.05462730876044|
|72 to 1292|389.25528202264536|.1385614893984463,.000849776850075|7.217012492730994,1176.7795273686247|
|305 to 5473|not reported by script|no root recovered|unavailable|

Fixed-point residuals 3.406e-13 and1.741e-11; determinant identity discrepancy <=1.3e-14 absolute. No claim that no root exists for q305; shooting sensitivity or chart/seed issue not isolated. In particular contraction at found roots does NOT imply the reciprocal eigenvalues are 389. This control disproves the shortcut DP=diag(r,t) as a general identity, but does not refute a limiting relation for the particular normalized critical cycle. The historical scale match persists as an empirical clue. Need actual m4 gauge-normalized candidate, correct domain and measured defect germ, or alternative exact invariant subspace to explain mu. No reason to restart extensive degree refinement for this purpose now. Fundamental physical eigenvalue 18.2 and stable spectrum still unexplained.

Reproduce OPENBLAS_NUM_THREADS=1 python research/scripts/168/finite.py. Python3.13.5, NumPy/SciPy/Numba local environment. Exact executed script git blob2c80da1de51d2641848b425f05ef83dcf857902f SHA256 acc6177891ef113f06e3c790cc7a2823ade32deefc5b97a47c26786e37632361. Output finite.log SHA256 88a37b16a64bc52fac2b8932f08e56fce4367a2dde62e155ea03daaa67f8b4b9. Short deterministic computation, no expensive arrays to preserve; all recovered root/scale data in log. Next finite analytical task: use reversibility constraints on commutator germ, distinguish common gauge from relative perturbations; avoid treating inverse vertical scale as a proved spectral formula.
