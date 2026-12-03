# 112. Continuous kink pinning profiles and a distance-dependent generating map

2026-12-03. Continuation of 111. PROVEN: constrained-action symmetry and derivative, symplecticity of the specified bond generating map on regular twist branches, nonidentifiability from uniform-spacing data alone. NUMERICAL: 63 profiles on two grids, 14 finite-period crossing diagnostics at inherited K, two physical-K crossings for m=4. CONJECTURE: the chosen pairwise extension approximates the true nonuniform kink reduction. OPEN: independently constrained multiple kinks and control of nonuniform effective interaction, convergence at higher generations, physical-K crossings for other classes. Manuscript unchanged.

## 1. Continuous phase profiles

For rotation 1/q write x_j=(j+t)/q+u_j, periodic u, sum u=0. Minimize locally over u at fixed t the standard-map action S=sum[(1/q+u_(j+1)-u_j)^2/2+K(1-cos(2πx_j))/(4π²)]. This is a collective mean phase, not necessarily the geometrical kink center. A stationary constrained branch satisfies g_j=mu for all j, g_j=2u_j-u_(j-1)-u_(j+1)+K sin(2πx_j)/(2π). The envelope identity S'(t)=mean(g_j)=mu follows by differentiating x_j and sum u=0. Cyclic relabeling implements t→t+1; reflection x_j→-x_(-j) implements t→-t. For a consistently continued reflection/cyclic branch S(t)=a0+sum a_n cos(2πnt). These symmetries map stationary solutions; global uniqueness is not asserted.

Float64 orthonormal basis Z for sum u=0, damped Newton at t=0 continued from K=0 in 101 steps, then along t. Convergence target max|Z^T g|<3e-15, max60 steps, up to25 halvings, Hessian H=2I-shift-shift^T+diag(K cos(2πx)). The local minimum was tested by eigenvalues of Z^T H Z. For each m=4…10 use 108's K reference, q=m-1…m+6 and q=32. N=128 and 256 uniform t values, 63 profiles per grid, 8064+16128=24192 constrained states (each is an entire q-cycle with imposed phase); 96768+193536=290304 component coordinates, excluding continuation. Min projected Hessian eigenvalue on N=128 grid .1051043; max projected residual 2.9741e-15, max Fourier envelope mismatch over n=1…8 4.6908e-16; max imaginary Fourier coefficient 7.932e-18. Max absolute change of a1…a4 under grid doubling respectively 6.736e-18,5.969e-18,7.646e-18,5.890e-18. Not a certified numerical error bound.

At q=m:
|m|a1 (signed)|a2/abs(a1)|abs(a3/a1)|abs(a4/a1)|
|--:|--:|--:|--:|--:|
|4|.000241982190813247|.003057426576|2.0154650e-5|1.7985470e-7|
|5|-.0000972040958871743|.002200784800|1.0228861e-5|6.4105260e-8|
|6|.0000432706331984989|.001549499114|5.0024255e-6|2.1716500e-8|
|7|-.0000207110309660091|.001079935880|2.4073613e-6|7.2019886e-9|
|8|.0000104792406283221|.000750318320|1.1543530e-6|2.3802789e-9|
|9|-.00000554504056792019|.000521938095|5.5585030e-7|7.9255106e-10|
|10|.00000304572411088001|.000364476417|2.7006212e-7|2.6816456e-10|

For even q the first coefficient is positive, odd q negative; shift t by q/2 mod1 to align the first harmonic (also aligns measured signs of higher coefficients in these data). This is a phase convention for uniform cells, not a proof of a consistent geometric center in nonuniform arrays. Higher harmonics can be larger for q=32, e.g. m4 |a2/a1|=.03753; do not generalize the near-sinusoidal statement to arbitrary q. Two-point gap S(0)-S(.5)=2 sum odd a_n, so a1 can be inferred approximately but a2 is invisible. For m4,q4 difference between |gap| and 2|a1| is about 9.755e-9. The q32 gaps agree with 109 isolated gaps to their appropriate precision; q32 phase mean is a finite reference, not certified isolated action.

## 2. Candidate pair generating function

Define d=y-x (positive spacing in iteration units) and
G(x,y)=V(d)+(lambda/2) sum[n=1..N] A_n(d)[cos(2πnx)+cos(2πny)].
V(d) is log-cubic spline of a0(q)-a0(32), A_n(d) log-cubic spline of abs(a_n(q)), q=m-1…m+6, not-a-knot boundary condition (SciPy CubicSpline default). Restrict d to interpolation interval; no extrapolation. N=1 or 2. At d integer q in sampled interval, G agrees with truncated uniform constrained phase profile up to additive constant in parity-aligned phase. lambda=1 physical amplitude, other lambda only diagnostic. Choice of symmetric bond allocation and interpolation is not uniquely implied by phase profiles. Data never fit to critical residue or kick.

Canonical map p=-G_1, p'=G_2, with y solved implicitly. On branch G_12≠0, implicit function theorem gives local map with dp'∧dy=dp∧dx from dG=-p dx+p' dy. Jacobian in (x,p) is [[-G11/G12,-1/G12],[G12-G22 G11/G12,-G22/G12]], determinant1. For a single harmonic a=A_n, k=2πn, C=cos(kx)+cos(ky), the Hessian additions (lambda absorbed into a):
G11 += a'' C/2 + a' k sin(kx) - a k² cos(kx)/2;
G22 += a'' C/2 - a' k sin(ky) - a k² cos(ky)/2;
G12 += -a'' C/2 + a' k [sin(ky)-sin(kx)]/2.
Base Hessian V'' times [[1,-1],[-1,1]]. Amplitude derivative terms are retained. No global twist guarantee; G12<0 checked at computed orbit states.

## 3. Independent criticality in lambda at inherited physical K

Stationary trajectories with mean spacing m+p/q, two reflection branches, sparse projected cyclic Newton. Continue lambda from 0 in .01 increments, first nontrivial adjacent crossing with max R>.02, Brent xtol1e-11. Periods q=m²+1, Q=mq+m (17,72 through 101,1020). Float64; no binary128 precision claim. Full residual max6.25e-17 on final states; max residue mismatch ~1.37e-7 (m9,N1), higher-period stability precision limited. No action scaling measured here.
|m|lambda_cross N=1|lambda_cross N=2|R positive N=1|R positive N=2|
|--:|--:|--:|--:|--:|
|4|1.01370941|.98960160|.17910103|.17891628|
|5|1.00604807|.98924193|.15970617|.15962272|
|6|1.00269647|.99106576|.14362255|.14358503|
|7|1.00117122|.99311149|.13032557|.13030839|
|8|1.00047036|.99485308|.11926238|.11925429|
|9|1.00015345|.99620805|.10996601|.10996204|
|10|1.00001657|.99722203|.10206835|.10206635|

All spacings at final crossings between m and m+.36; two branches have opposite-sign residues. The N1 physical kick requires only +1.37% at m4, decreasing to roughly +0.0017% at m10. N2 shifts crossing to below1, not uniformly better: this is evidence that higher harmonics of the uniform constrained profile do not necessarily transfer to nonuniform dynamics by simple endpoint sharing. Neither apparent accuracy nor agreement of residues proves an exact reduction. Comparison uses inherited K and early finite convergents, not true Kc. The logarithmic interpolation is a new modelling choice.

## 4. Predict K with fixed lambda=1

Recompute all nine profiles (64 t nodes) for each trial K, rebuild generating map, independently solve adjacent crossing as a function of K with lambda fixed to1. Informed bracket [.80,.81] for m4, from reference neighborhood, not a blind global search. Brent xtol2e-10, continue lambda to1 at each trial. Both completed:
N1: K=.8072852345335991, R=.179092248658, mismatch4.23e-13;
N2: K=.8028047220796931, R=.178924432128, mismatch3.90e-12.
Compare SAME periods 17,72 standard-map crossing .804764735755973 (108), relative signed deviations +.3132%, -.2436%. No parameter fitting to that crossing; bracket uses prior knowledge. No interval certification. The full run reached timeout after these two completed roots; m7 and m10 were not completed, do not invent their K predictions. No independent orbit solver yet.

## 5. Nonuniqueness and next step

Uniform data cannot fix the true nonuniform generating function even if all harmonics known: add B(d)(cos(2πx)-cos(2πy))² with arbitrary smooth B. For integer d it is zero, as are its first derivatives, so every uniform profile and its first variation is unchanged. Second derivatives can differ, and the correction is generally nonzero at noninteger d. It preserves diagonal period-one symmetry and generates a locally symplectic map where mixed Hessian remains nonzero. Thus one-kink uniform actions do not determine all effective bond couplings or stability; a family of nonuniform maps fits the same data. The next diagnostic is to constrain at least two kink phases independently in an original rotation 2/q orbit, measure the mixed action and compare with the sum of proposed bonds. Need a robust phase definition for nonuniform cells; a single global sum constraint is insufficient. Then test corrected physical K and higher generations. No connection to fundamental hbar established.

## Reproduction

Actual runs in /tmp/klin112; Python/NumPy2.3.5/SciPy1.17.0, deterministic; source preserved in scripts/112. Commands from that directory: OPENBLAS_NUM_THREADS=1 python phase.py 128 > out.txt; same with 256 > out256.txt; OPENBLAS_NUM_THREADS=1 python maptest.py out256.txt; OPENBLAS_NUM_THREADS=1 python predict.py (partial due to time limit). phase.py output: m,q,a0,a1…a4, signed gap, min eig,max residual, envelope mismatch,max imaginary coefficient. No manuscript changes.