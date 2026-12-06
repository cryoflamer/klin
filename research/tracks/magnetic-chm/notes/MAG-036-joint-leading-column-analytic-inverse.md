# MAG-036. Аналітичне спільне обернення двох сімей провідних граничних стовпців

2026-12-06, #50, окремий скінченний крок за запитом автора. PROVEN: analytic right inverse on germs for the combined leading boundary-column family of MAG-009 in the resummed continuous H4+H6 model of MAG-034; equivalently solvability of the entire projected scalar resonance equation with analytic code and analytic internal generator in this model. The divergent restricted inverse of MAG-035 is bypassed by using both families and imposing auxiliary full-diagonal conditions. VERIFIED exact matrix entries, six direct chart comparisons (24 full +24 even-projection coefficients), exact monomial inverse through w^64. OPEN genuine higher-degree code response, discrete cohomology, nonlinear physical CHM convergence. Вихідний HEAD 549ac9b7666686d406e5856e136d35bcac23ed2a. #9/#10 and checkpoint 263 unchanged; D30 uncorrected. External priority not checked.

## 1. Model and unprojected auxiliary family

Keep H=H4+H6=(κ/2)x²y² A, A=1+(x²+y²)/12, κ=-2/9, and the exact analytic noncanonical axis-pointwise chart chi of MAG-034. Let J=det Dchi, j=J∘chi^(-1), w=uv=xy sqrt(A), z=w². For symmetric even-even analytic S divisible by x⁴y⁴, the resonance condition is Pi[(S−C)∘chi^(-1)/j]=0. Here C is allowed to be an analytic combination of *leading* columns B_D of MAG-009 for every even D>=8 (not the full true target-code differential). MAG-035 showed that restricting to D divisible by 4 gives a divergent inverse for some polynomial diagonal data.

Let a=f2=-1/6, p=x+y, q=xy and g(p)=Σ_(even D>=8) g_D p^D. Define
L[g]=q g''(p)−2p g'(p)+4g(p)+2x g'(x)−4g(x)+2y g'(y)−4g(y).
For g=p^D the first three terms are exactly (x∂x−2)(y∂y−2)(x+y)^D, and the remaining terms remove the two pure-axis monomials. The coefficient at x^i y^(D−i), 0<i<D, is (i−2)(D−i−2) binom(D,i); no parity restriction yet. Denote this polynomial C_D. Let E be independent even parity projection in x,y. Since D even, E C_D retains only even-even monomials; i=2,D−2 vanish and i=0,D were removed. Thus
E L[g]=Σ_(D even>=8) [D(D−1)/(8a)] g_D B_D.
Analyticity of g implies analyticity of the even code variation with delta f_(D−2)=D(D−1)g_D/(8a), since polynomial multipliers do not destroy convergence (use a smaller disk). Its odd partner may be chosen by the exact reciprocal-derivative parity prescription, but the resulting higher-degree target-map variation is NOT included in L.

The key is to use an auxiliary full diagonal transform (without E):
M_w[g]=Pi[(L[g]∘chi^(-1))/j],
viewed as a function of w rather than z. It contains all integer powers w^k, k>=4. The chart commutes with sign changes and swap, and j is even-even. Therefore Pi of E L[g] equals the even part in w of M_w[g]. For any prescribed analytic s(z)=O(z²), it suffices to solve the stronger equation M_w[g]=s(w²). This fixes extra conditions (vanishing of all odd powers of w) to select one right inverse; these are auxiliary, not physical restrictions.

## 2. Exact parametrization of the complex level contour

Use the parameter t defined by the value p=t on x=y, hence
w(t)=t²/4 sqrt(1+t²/24).
As a function of t² this has nonzero derivative at zero and analytic inverse. On the contour put c=cos(theta), p=t c and q=(t²/4) Q(t²,c²). From w=q sqrt(1+(p²−2q)/12) obtain
Q² [1+t²(c²−Q/2)/12]=1+t²/24,
Q(0,b)=1 for b=c².
Implicit function theorem gives Q analytic in t² and b on a uniform neighborhood of {0}×[0,1] (the derivative in Q is 2 at t=0, independent of b). Also Q(t²,1)=1 by uniqueness. Consequently
R(t²,b)=(Q(t²,b)−b)/(1−b)
extends analytically at b=1, and R(0,b)=1. Use the square-root branch equal to 1 at t=0. The contour in original variables is
x=(t/2)(cos theta+i sin theta sqrt(R)),
y=(t/2)(cos theta−i sin theta sqrt(R)).
It satisfies p=t cos theta, xy=q, w=w(t) exactly. For real small t>0, x,y are conjugate, Q,R>0, and chi also maps this pair to conjugates u,v because its two multipliers are interchanged by swap. Thus |u|=|v|=sqrt(w), uv=w; the contour has winding number one, by continuity from its leading t/2 exp(±i theta) parametrization, and is a reparametrization (or a degree-one covering in the integration sense) of the standard torus circle. This justifies evaluating the diagonal by its contour average. Identities extend to complex t by analyticity.

At fixed p, w_q=sqrt(A)−q/(12 sqrt(A)). The elementary Jacobian identities dp∧dq=(x−y)dx∧dy and dp∧dw=w_q dp∧dq give
dx∧dy=−i K dw∧dtheta,
K(t²,c²)=1/[w_q sqrt(R)],
since x−y=i t sin theta sqrt(R) and p_theta=−t sin theta. This extends over sin theta=0 by continuity. In the u,v chart standard angular coordinate phi gives du∧dv=−i dw∧dphi. As dx∧dy=du∧dv/j, the factor K incorporates exactly the inverse density j and the angular reparametrization. K(0,b)=1, analytic uniformly as above. This is a contour calculation of the scalar diagonal, not a replacement canonical chart for the physical map.

Therefore the exact endpoint-parameter operator is
M[g](t)=M_w[g](w(t))=(1/(2π))∫_0^(2π) K [ (t²/4) Q g''(t c)−2t c g'(t c)+4g(t c)+2xg'(x)−4g(x)+2yg'(y)−4g(y)] dtheta.
The argument of the main code g is t cos theta, exactly and independently of its degree.

## 3. Uniform analytic inverse: proof

For each even D>=8 define m_D(t²)=t^(-D) M[p^D](t); it is analytic in t² near zero. From the displayed integral its leading value is
d_D=m_D(0)=(D/2−2)² mu_D,
mu_D=(1/(2π))∫ cos^D theta dtheta=binom(D,D/2)/2^D.
Indeed the main terms give [D(D−1)/4]mu_(D−2)+(4−2D)mu_D, with mu_(D−2)=D/(D−1) mu_D, and the pure-axis terms average to zero at t=0. All d_D>0. Equivalently this is the leading central coefficient C_D after w=t²/4.

Choose R0>0 small so Q,R,K analytic and bounded on a neighborhood of |t|<=R0 and real theta; also |x/t|,|y/t|<=3/4 (at t=0 they are 1/2 in modulus). The implicit functions and analytic branches above admit such a uniform radius by compactness. Let C0 denote a constant independent of D. For complex |t|<=R0, using the integral and real c,
|m_D(t²)| <= C0 [ D(D−1) mu_(D−2)/4 +(2D+4) mu_D +4(D+2)(3/4)^D ] <= C1 d_D.
The first inequality absorbs bounded K,Q in C0. For the second, (D/2−2)²>=D²/16 for D>=8, mu_(D−2)/mu_D=D/(D−1); also mu_D>=1/(D+1) because the central binomial coefficient is the largest of D+1 coefficients with sum 2^D. Thus C1 can be chosen uniform in D. No exact value of R0 or C1 needed for the local-germ theorem.

By Cauchy, write m_D(t²)=d_D+Σ_(j>=1)m_(D,j)t^(2j), |m_(D,j)|<=C1 d_D R0^(-2j).
On even series starting at degree 8 define the complete input space with norm ||g||_r,d=Σ d_D |g_D| r^D, and output space with norm ||h||_r=Σ |h_D| r^D. The diagonal operator M0 g=Σ d_D g_D t^D is an isometric isomorphism of these spaces. The perturbation satisfies
|| (M−M0)g ||_r <= C1 Σ_(j>=1)(r/R0)^(2j) ||g||_r,d.
Choose r>0 so that the factor C1 r²/(R0²−r²)<1. Then M=(I+(M−M0)M0^(-1))M0 is analytically invertible between the specified spaces by a norm-convergent Neumann series. In particular for any analytic target h(t)=s(w(t)²), choose r also inside its convergence radius; h is even and O(t^8), belongs to the output space. Its unique g in this auxiliary full-diagonal problem is analytic, since d_D bounded below by a positive constant; its derivatives are analytic on the open disk. The analytic identity M_w[g]=s(w²) follows from the locally invertible relation w(t) in t². Taking even projection gives Pi[(E L[g]∘chi^(-1))/j]=s(w²).

This proves existence of an analytic right inverse for the original *joint leading-column* scalar compatibility on germs. Moreover for each analytic symmetric even-even S divisible by x⁴y⁴, set s=Pi[(S∘chi^(-1))/j]. Construct analytic C=E L[g] as above. Then S−C has zero transformed diagonal, so the exact angular primitive of MAG-034 gives analytic odd-odd antisymmetric P divisible by x³y³ with {H4+H6,P}+C=S. This establishes the whole linear continuous model with the combined leading columns; not only a scalar finite truncation. Radius choice depends on the chart and analyticity domain of target; no same-radius bound in the old round chart is asserted.

The divergence of MAG-035 is not contradicted: it constrained g to degrees D=0 mod4, whereas the auxiliary full-diagonal inversion uses D=2 mod4 as well. The extra odd-w equations organize the free parameters so the endpoint-parameter perturbation is bounded. Neither discarding the free family nor merely cancelling the first subdiagonal proves the theorem.

## 4. Independent exact coefficient diagnostics

The MAG-035 residue identity generalizes to the unprojected diagonal:
[w^k] M_w[p^(2l)] = [x^k y^k] C_(2l) A^(-(k+1)/2).
Denote c(l,i)=(i−2)(2l−i−2)binom(2l,i) for 0<i<2l, zero otherwise. For k>=l, d=k−l the exact coefficient is
U_(k,l)=binom(−(k+1)/2,d) 12^(-d) Σ_(p=0..d) binom(d,p)c(l,k−2p).
The endpoint matrix is
M_(k,l)=Σ_(j=l..k) U_(j,l) 4^(-j) binom(j/2,k−j)24^(-(k−j)).
Check M_(l,l)=(l−2)² binom(2l,l)/4^l and U_(l,l)=(l−2)² binom(2l,l). For odd l=2j+1, the normalized free-column coefficient U_(l+1,l)/c(l,l−1)=−(l+2)/12=−(j+3/2)/6, as MAG-035.

Executed /tmp/mag036.py using exact Python Fraction, SymPy QQ, and prior /tmp/mag034.py inverse-chart series. 61 diagonal identities l=4..64 and 30 free-column identities PASS. For six l=4..9 compared each k=l..l+3 against explicit inverse-coordinate substitution and inverse density from MAG-034, 24 full coefficients and 24 parity-projected coefficients PASS. Independently solved triangular U g=s(w²) for s(z)=z^8 (same monomial degree as prior finite diagnostic), k=4..64, checking both U and endpoint M equations exactly at each of 61 rows. Coefficients of g at D=32,34,36,40,48,64,96,128 respectively:
8.48811723225e−12, 2.67504300653e−12, 3.72792338234e−13, 1.53244689656e−15, 7.90641340012e−23, −2.99470647364e−35, −8.68388167444e−51, −8.20726660078e−65.
These are floating displays of exact rationals, not numerical convergence evidence used in proof. Last code degree is D−2=126. The proof is the uniform bound and Neumann argument in §3, not extrapolation of the finite roots. [Script](../scripts/MAG-036-joint-leading-column-inverse.py) retains executed algorithm with relative dependency path, minor comment/formula simplification; readback verified, repository wrapper not independently rerun. No new full physical jets or trajectory calculations.

## 5. Scope and next step

This removes both the specific H6 variable-coefficient transfer and the restricted resonant Gevrey obstruction *within the continuous leading-column model*. It does NOT show that the actual CHM differential has the same range: higher-degree contributions of each code variation are absent from C. Also the discrete map can exhibit accumulating complex resonances even in the H4 model (MAG-010). Next bounded direction: express the exact differential of the target map in an integral or level-contour form (MAG-031), and test whether its higher response can be reduced to analytic kernel perturbations with controlled arguments after the same endpoint parametrization. If they instead involve different analytic arguments and degree growth, isolate the leading obstruction; do not claim small operator norm without proof. Full analytical CHM OPEN.
