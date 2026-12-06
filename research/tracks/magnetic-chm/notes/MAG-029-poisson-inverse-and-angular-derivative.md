# MAG-029. Нелінійна дужка Пуассона після резонансного обернення

2026-12-06, #50, окремий скінченний крок. PROVEN у некритичній схемі MAG-009/028: рівномірна L1-оцінка граничного профілю, angular L1-to-sup inverse; точна cancellation однієї похідної у bilinear operator K{F,K H}, bound O(s+n) замість O(sn) за однорідними степенями, і sharp лінійна нижня межа для допустимого модельного сімейства. VERIFIED 1296 мономіальних identities, exact positive-kernel decomposition for 63 degrees, 31 exact nonlinear inverse test. OPEN застосування до повної фізичної nonlinear recursion та збіжність. #9/#10, checkpoint 263 незмінні. D30 не компенсовано. Пріоритет не перевірено.

## 1. Angular profiles and convention

Нехай D even, W_D симетричні even-even поліноми, divisible by X^4Y^4, κ!=0 (κ=-2/9 у scaled r=1), a=f2!=0. K_D H — внутрішній odd-odd антисиметричний генератор степеня D-2, визначений MAG-009: {H4,K_D H}=H−ε B_D, H4=κ X²Y²/2, ε=H_C/B_C if D divisible by 4, else 0, C=D/2. {F,G}=F_X G_Y−F_Y G_X. На торі X=e^(iφ),Y=e^(iψ), θ=φ−ψ. Однорідний F_s=e^(is(φ+ψ)/2) f(θ); G_n аналогічно g(θ). Angular frequency monomial X^a Y^b is (a−b)/2. For even s,n all frequencies integral. Denote ||F_s||_* sup on unit bidisk, equal to ||f||∞; normalized ||f||_1=(1/(2π))∫|f|.

Exact algebra (Euler and angular operators E=X∂X+Y∂Y, T=X∂X−Y∂Y):
2XY {F,G}= (T F)(E G)−(E F)(T G).
After factoring the unit phase of degree s+n−2, bracket profile = (n f' g−s f g')/i. No product of two radial derivatives. Also n f'g−sfg'=n(fg)'−(s+n)fg'. Here primes are θ derivatives and i is imaginary unit. Exact 1296 tests of coefficient identity for exponents 0..5; analytic identity itself elementary.

## 2. Uniform L1 bound of the boundary profile

For D=4l>=8, C=D/2, N=binom(D,C), β_i=(i−2)(D−i−2)binom(D,i)/[(C−2)^2 N], i even 4..D−4. The angular boundary profile β(θ)=sum β_i e^(i(i−C)θ) is B_D/B_C after phase extraction. Extend first to all even i=0..D. Define q_i=binom(D,i)/N, q2_i=binom(D−2,i−1)/binom(D−2,C−1) (zero when i−1 is out of range). Then
β_i^ext=A q2_i−B q_i,
A=C²/(C−2)², B=(2D−4)/(C−2)², A−B=1.
Proof: (i−2)(D−i−2)=i(D−i)−2D+4; i(D−i)binom(D,i)=D(D−1)binom(D−2,i−1). Exact binomial central ratio gives A. The two associated Fourier profiles q,q2 are nonnegative: average centered binomial kernel 2^d cos^d(θ/2) under θ->θ+π, d=D or D−2 respectively, divide by corresponding central binomial coefficient. Both d even, parity retained is the even centered frequency. Thus each has normalized L1=1, even for D−2=4l−2 because the retained monomial exponent i−1 is odd and centered exponent is even.

At i=2,D−2 extended β vanishes; at i=0,D coefficient equals −B/N. Removing those two edge modes has norm <=2B/N. Therefore ||β||_1<=A+B+2B/N=1+2B+2B/N<8, since B<=3 for C>=4 and N>=70. In fact ||β||_1=1+O(1/D) by lower bound |mean β|=1. This bound differs from sup norm Θ(sqrt D) in MAG-028. Exact decomposition and numeric rational upper-bound inequalities tested for D=8..256 step4, 63 degrees.

## 3. L1-to-sup inverse and angular derivative

For even symmetric profile h of H∈W_D, inverse profile p is odd and p(0)=p(π)=0. MAG-009 implies p'=−i(h−h0 β)/(2κ) when D divisible by 4; otherwise p'=−ih/(2κ), h0=0. Here h0 central Fourier coefficient, |h0|<=||h||_1. Thus
||p'||_1 <= 9 ||h||_1/(2|κ|).
On [0,π] integrate from the nearer endpoint in integral variation: min(∫_0^θ |p'|,∫_θ^π |p'|) <= (1/2)∫_0^π |p'|. Since p' even periodic, the last integral equals π||p'||_1. Hence
||K_D H||_* <= 9π ||h||_1/(4|κ|).
Uniform in D. For general sup input also use sharper MAG-028 estimate ||K_D H||_*<=A0 ||H||_*/|κ|, A0=(2+3π)/4. This derivative is tangential, not ∂X or ∂Y; the radial loss in MAG-028 remains.

## 4. Combined nonlinear estimate, one degree factor instead of product

Let F_s symmetric even-even homogeneous and divisible by X²Y², s even>=4. Let H_(n+2)∈W_(n+2), n even>=6, G_n=K_(n+2) H. Then {F_s,G_n}∈W_(s+n−2) by parity, swap anti-symplecticity and powers on axes. Define B(F_s,H)=K_(s+n−2){F_s,G_n}, degree s+n−4.
Its input profile (1/i)[n(fg)'−(s+n) f g']; the first term has zero mean, and fg odd. Both pieces separately have admissible frequencies and divisibility (multiplication followed by division by XY and angular differentiation). For the full derivative piece the inverse is exactly −n fg/(2κ), since no central coefficient and primitive fixed by oddness. The second piece is controlled by L1-to-sup:
||B||_* <= n/(2|κ|)||f||∞||g||∞ +(s+n) 9π/(4|κ|)||f||∞||g'||_1
<= [ (2+84π)/8 ] (s+n)/|κ|² ||F_s||_*||H_(n+2)||_*.
This uses MAG-028 A0 for g and §3 for g'. Loose explicit constant, not optimal. It is a uniform bilinear bound with a single degree factor; naive Cauchy homogeneous derivative estimates for bracket + inverse give O(sn) (or worse if splitting projection/inverse).

For analytic series in A_r of MAG-028, bilinear extension homogeneous by total degree, input degrees s and n+2, output s+n−4 = s+(n+2)−6. For 0<r'<r,
||B(F,H)||_(A_r') <= C0/(|κ|² r'^6) [r/(r−r')] ||F||_(A_r)||H||_(A_r),
C0=(2+84π)/8. Use (s+n) (r'/r)^(s+n+2) <= 1/(1−r'/r) and convolution. This is a one-radius-loss bound, not a same-radius algebra estimate or a closed nonlinear convergence theorem. No claims that all actual forcing terms have form B; the actual map uses compositions, symplectic lifting and functional code corrections in addition.

## 5. Sharp obstruction even inside admissible symmetry classes

Take fixed F_12=X^4Y^8+X^8Y^4 (||F||_*=2), n divisible by 4, n>=8,
G_n=X^(n/2−1)Y^(n/2+1)−transpose.
H_(n+2)={H4,G_n}=2κ[X^(n/2)Y^(n/2+2)+transpose], ||H||_*=4|κ|, D_in=n+2=2 mod4, so K H=G exactly. Output bracket degree D=n+10=2 mod4, C=D/2. E_j=X^(C−j)Y^(C+j)+transpose; R_j=X^(C−j−1)Y^(C+j−1)−transpose.
Exact:
{F_12,G_n}=(2n+12)E_1+(12−2n)E_3;
K_D{F_12,G_n}=(n+6)/κ R_1+(6−n)/(3κ) R_3.
No central boundary compensation available/needed in these blocks under the fixed eps=0 choice of MAG-009. Hence coefficient extraction gives norm >=(n+6)/|κ|; relative to ||F||_*||H||_* at least (n+6)/(8|κ|²). Linear growth is unavoidable in this bilinear class with this fixed inverse, even after full homological integration. This is a synthetic admissible model, not a physical nonlinear sequence and not a proof of factorial growth. At output D=2 mod4 other code gauges may choose nonzero ε; the example concerns exactly K of MAG-009/028. In particular do not infer that optimizing all gauges cannot improve physical forcing.

## 6. Verification and next step

Executed /tmp/mag029.py, Python/SymPy exact arithmetic: 1296 monomial identities, 63 degrees of exact positive kernel identities, 31 exact bracket and inverse tests n=8..128 step4, all PASS. [Script](../scripts/MAG-029-poisson-inverse.py) contains equivalent executed checks, readback verified. No new full physical jets, independent F^4 or trajectories. Next bounded direction: isolate actual low-order angular profiles F_s of the physical return in the same canonical gauge (and code variation) and determine whether the leading radial factor n cancels between nonlinear terms rather than within an arbitrary individual bracket. Alternatively derive a genuinely controlled Newton scheme for the discrete map, not just the leading homological operator. Full CHM OPEN.
