# 178. Higher-period physical lens test of the [2,8] quotient class

2026-12-04. NUMERICAL, with exact conditional symmetry reduction. Continuation of 177. No fit to standard-map parameters or multiplier, no manuscript changes.

## Stable stationary-orbit reconstruction

Previous long shooting at 176 had a near-parabolic branch. Do not reuse it. At the independently found 177 crossing k=1.26517442486694926322371955389522, start from its q1292 root x=-.7616345915990293830909100203237486. In canonical (t,P), P_j=sin((t_(j-1)+t_j)/2). The exact stationary equation is sin((t_(j-1)+t_j)/2)+sin((t_j+t_(j+1))/2)-k sin(t_j)=0. For the self-antipodal reversor branch q divisible by four, t_(-1-j)=t_j, t_(j+q/2)=-t_j. Thus m=q/4 independent angles a_j, with ghost boundaries a_-1=a_0, a_m=-a_(m-1). The full sequence is (a,-reverse(a),-a,reverse(a)). A stationary solution with cos((t_j+t_(j+1))/2)>0 and compatible natural inverse branch gives the actual lens map. Reduced Jacobian tridiagonal: off-diagonals .5 cos(midpoint), diagonal sum of two off-diagonals minus k cos(a_j), with reflected ghost correction at ends. Tangent equation H a_k=sin(a). This avoids ill-conditioned long shooting and imposes the exact inversion sector, not residue values.

Use seed.py to refine q1292 quarter orbit in float64, interpolate its full angle hull with periodic cubic spline in phase (j+1/2)p/q mod 1, and seed q23184 quarter orbit (p=5473). Newton with banded solves and damping; 14 corrections for q23184, residual4.44e-16. Initial interpolated and refined seed vectors preserved. Binary128 quarter.cpp independently solves the stationary equations with Thomas elimination, damping, residual target2e-32, differentiates half monodromy using total orbit derivatives; quotient residue r=(2+tr H_half)/4. At each crossing evaluation require correct winding, minimal separation >1e-7, regular inverse and physical ray inequalities. Newton in k from original 177 lens crossing, correction <=1e-5, 15 iterations max, crossing tolerance1e-17. At initial point q23184 r=.23477071565284965, q1292 r=.13982224722193787; after five corrections both match. All six rows preserved; no critical multiplier fitted.

## Results

New crossing k=1.2651635706954771728892805981123809
x1292=-.761616531252891965037046484270687627
x23184=-.761616526687163020330923590526690586
r646=.135073224778789419916079294599868803
r11592=.135073224778789419963933871080388871
r646,k=430.078987664672207512436987823662495
r11592,k=6893.82904686867315096246179460166065
ratio=16.0292161314416848740000212705837521.
Crossing mismatch4.78546e-20. Max final stationary residual3.852e-34, max final tangent residual2.812e-32, half determinant error2.908e-25. Compare 177 standard map same-phase multiplier16.030501304904256 and r=.13490594484456594. Relative multiplier difference .00801705%, down from .13101095% on q36->646 (16.3415-fold improvement). Residue difference likewise smaller (.00016728 vs .00511299). Not rigorous limiting exponent or error estimate.

## Independent audit

The unmodified 177 lens_cross and audit executables (source hashes as in 177 manifest) fail the old 1e-26 shooting tolerance on q23184; logs retained, no claim those tests pass. check.cpp instead propagates the actual map directly from the binary128 accepted initial root, without re-solving the ill-conditioned shot. All 24476 collisions physically admissible, min disk margin .41202334840931473, min flight .32692005555827410, max ray component discrepancy1.571e-33. Direct q23184 full closure1.677e-25, half antipodal error1.954e-25, max angle difference against reconstructed stationary orbit1.954e-25. Direct quotient residue .135073224778789404246490179358112519 differs from stationary result by1.572e-17. For q1292 full closure1.383e-27, antipodal1.170e-27. Central differences re-solve the quarter stationary orbit at k +/-1e-9 and1e-10. At latter step relative derivative discrepancy q1292 1.6455e-14, q23184 4.2414e-12; at former 1.6455e-12 and4.2414e-10. Strong independent checks of the physical branch and analytic slopes, not interval certification or global twist.

## Reproduction and stopping point

GCC14.2.0 libquadmath, Python3.13.5 NumPy2.3.5 SciPy1.17.0. Exact executed source and all data archived in checkpoints/178/manifest.json; rematerialized and byte-compared every member, parsed both accepted angle vectors as finite Decimal values with correct lengths. 36 significant digits of binary128 state in text, sufficient for round-trip; no rounded float64 replacement. Run OPENBLAS_NUM_THREADS=1 python seed.py, g++ -O2 quarter.cpp -lquadmath -o quarter, ./quarter 1.26517442486694926322371955389522 > quarter.log; g++ -O2 check.cpp -lquadmath -o check; ./check 1.2651635706954771728892805981123809 > check.log. Exact original seed.py includes an unused conditional spline alternative; executed branch periodic cubic spline. No more high-period refinements needed for the requested direction-of-convergence test. Remaining open: exact irrational criticality, full function convergence and universality class proof. These two independent finite comparisons support the quotient interpretation, but do not establish symmetry-induced crossover exponents or novelty.
