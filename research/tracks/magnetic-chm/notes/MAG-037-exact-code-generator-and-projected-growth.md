# MAG-037. Точний генератор варіації CHM і квадратичний ріст вільного резонансного стовпця

2026-12-06, #50, окремий скінченний крок за запитом автора. PROVEN: exact analytic pulled-back scalar generator of the target code differential, telescoping fourfold generator; exact next projected coefficient of a free code column in the continuous model's contour MAG-034–036, quadratic normalized growth; failure of the specific bounded perturbation estimate needed to directly reuse MAG-036's Neumann argument with true projected columns. VERIFIED: symbolic rational stencil, four finite generator checks n=8,12,16,20, independent one-step and four-step differential comparisons n=8,12 (and n=6,10,14,18 in preliminary runs). OPEN analytic inversion of the actual joint code operator, full discrete cohomology, nonlinear physical CHM convergence. #9/#10, checkpoint 263 unchanged, D30 uncorrected. External priority not checked.

## 1. Exact scalar generator instead of differentiating the formal logarithm

Use the exact analytic canonical CHM chart of MAG-031, x,y; h=1/f', S=x+h(x)y=f^(-1)(f(x)+f(U)), F(x,y)=(U,Y), Y=f'(U)(U-S). Assume f analytic, f(0)=0,f'(0)=1. Fix the additive constant of each primitive by value zero at zero.

Define A_f(s)=integral_0^s r f'(r) dr, and K_f(x,U)=A_f(S)-A_f(x)-A_f(U). Here S is considered at fixed x,U, not fixed x,y. By implicit differentiation K_x=f'(x)(S-x)=y, K_U=f'(U)(S-U)=-Y. This is the type-one generating function in the convention y=K_x,Y=-K_U. For arbitrary infinitesimal analytic df, let G'=df, G(0)=0. At fixed argument s, dA_f(s)=s df(s)-G(s). The variation of the upper argument S contributes S(df(x)+df(U)-df(S)); hence
dK_f=(S-x)df(x)+(S-U)df(U)+G(x)+G(U)-G(S).
Put P(x,y)=dK_f(x,U(x,y)). Then the exact code differential at fixed canonical input satisfies dF=DF X_P, X_P=(P_y,-P_x). To prove, differentiate y=K_x at fixed x,y, giving dU=-U_y dK_x. With P_y=dK_U U_y, P_x=dK_x+dK_U U_x, the first component of DF X_P is precisely -U_y dK_x; the second is -Y_y dK_x-dK_U by det DF=1, agreeing with differentiation of Y=-K_U. The varying area chart is included automatically because the generating function was written in canonical momenta.

For T=F^4 and z_k=F^k(z)=(x_k,y_k), the chain rule and symplectic pullback of Hamiltonian vector fields give dT=DT X_(P_T), P_T=sum_(k=0..3) P∘F^k. This is the generator pulled back to the source of T, not the formal logarithm differential. Let L=G(x)-h(x)y df(x). Since h(U)Y=U-S, directly
P=2G(x)-G(S)+L∘F-L,
P_T=sum_(k=0..3)[2G(x_k)-G(S_k)]+L∘T-L,
S_k=x_k+h(x_k)y_k.
Thus the endpoint terms telescope exactly. The last term is a discrete coboundary but L is not generally an axis-fixing, B-preserving generator; do not discard it in the full constrained conjugacy problem. The formula itself requires no analytic embedding of T into a Hamiltonian flow.

## 2. Projected true free-column response

Use low coefficients h=1+x/3−x²/18+x³/54−x⁴/216+O(x⁵), as MAG-031. n divisible by 4, n>=8. Choose df=x^n−2n x^(n+1)/(3(n+1))+O(x^(n+4)), with next even code coefficient set to zero. Since h²=1+2x/3+O(x⁴), dh=-h² df' is odd through degree n+2. An exact analytic completion preserving even h can be obtained by taking the odd part of this dh and integrating df'=-dh/h²; higher terms cannot affect the calculation through generator degree n+4. Analytic base h with the prescribed even part and these low odd coefficients may be used; only these low jets matter.

P_T starts in degree n+2, with leading polynomial B_(n+2) from MAG-009. Write C=n/2+2, N=binom(n+4,C), b_n=[x^C y^(C-2)] B_(n+2) (equal to transpose neighbor). By MAG-009,
b_n/N=−n(n−4)/(12(n+1)(n+3)).
The diagonal functional from MAG-035 generalizes to arbitrary k:
[w^k] Pi[(P_T∘chi^(-1))/j]=[x^k y^k] P_T A^(-(k+1)/2),
A=1+(x²+y²)/12, w=uv=xy sqrt(A), chi and j from MAG-034. This is an auxiliary projection using the continuous model contour; it is not the exact obstruction of the discrete map. We take its even w part, as appropriate for the previous symmetric even-even block. Since C even, parity and transpose projection do not affect the coefficient at w^C.

The free column's first nonzero projected coefficient is
c_n=[w^C] Pi[(P_T∘chi^(-1))/j]=[x^C y^C] (P_T)_(n+4)−(C+1)b_n/12.
Indeed the leading B_(n+2) has zero coefficient at w^(C−1), where C−1 odd, and the two equal nearest coefficients contribute through the first term of A^(-(C+1)/2). The odd total degree n+3 cannot contribute.

The raw coefficient is exactly
[x^C y^C] (P_T)_(n+4)/N=−(n+4)(n³−28n²−6n−36)/[2592(n+1)(n+3)].
Derivation: F=J+O(3), T=id+O(3), so the terms G(x_k), L∘T-L have no coefficient at x^C y^C through degree n+4: their large axis exponent is at least n−1>C for n>=8. Thus use only −sum G(S_k), with G(s)=s^(n+1)/(n+1)−2n s^(n+2)/[3(n+1)(n+2)] to required order. The exact low arguments through degree 4 are:
S0=x+y+xy/3−x²y/18+x³y/54;
S1=−x+y−xy/3+x²y/18+xy²/9−x³y/54−x²y²/18−xy³/27;
S2=−x−y+xy/3+x²y/6−xy²/9+x³y/54−x²y²/18+xy³/27;
S3=x−y−xy/3−x²y/6−2xy²/9−x³y/54.
For each write S_k=ell_k+tail_k, then expand S_k^(n+e), e=1,2, by the first 4 binomial terms (at most 3 nonlinear factors can enter degree n+4). Coefficient at x^C y^C after multiplication by x^i y^j from the tail is a signed binomial with upper index n+e−a and lower C−i, a the number of nonlinear factors. Divide by N and use finite rising/falling factorial ratios. Since C even, the signs depend only on i and e−a+i. This yields the above rational expression by symbolic exact summation; see script --symbolic. In particular the cubic term from three quadratic shifts of S_k gives −4*binom(n+1,3)/(27(n+1))*binom(n−2,(n−2)/2), divided by N asymptotic to −n²/2592; all other terms at this coefficient are O(nN) before normalization. This independently explains the quadratic leading order without fitting.

Combine the raw coefficient and the leading-column contribution:
c_n/N=−(n⁴−33n³−136n²+156n−144)/[2592(n+1)(n+3)],
c_n/b_n=(n⁴−33n³−136n²+156n−144)/[216n(n−4)],
lim_(n->infinity,4|n) c_n/(n² b_n)=1/216.
The projected coefficient for *only* the leading B_(n+2) in MAG-035 would instead be c_n^lead/b_n=−(C+1)/12=−(n+6)/24. Check these signs against the finite data. The comparison also applies at this degree to the differential of the formal log: the difference of the pulled-back generator and log differential first involves a bracket with H4 and B_(n+2), which has zero central coefficient since {H4,x^a y^b}=κ(b-a)x^(a+1)y^(b+1). Its transformed projection at degree n+4 is therefore zero. This last observation does not assert equality of the entire two operators.

## 3. Consequence for the specific MAG-036 perturbation argument

Consider the natural extension of the MAG-036 auxiliary full-diagonal operator which adds the even-w projection of true-minus-leading response and leaves its auxiliary odd-w coefficients as in MAG-036. The input p^D, D=n+2, corresponds to df_n=D(D−1)/(8a), a=-1/6; the nonzero scalar cancels in relative coefficients. Let b_n^* be the hypothetical unprojected central coefficient at x^(C−1)y^(C−1) of the leading column with the even parity restriction removed. Then b_n/b_n^*->1 by its explicit binomial formula (same weights at bounded offsets). The leading auxiliary endpoint coefficient of the monomial is b_n^* 4^(-(C−1)), before applying the scalar df_n. Since w(t)=t²/4 sqrt(1+t²/24), the even-w true-minus-leading difference begins at w^C, so its first endpoint coefficient is (c_n−c_n^lead)4^(-C). Consequently its normalized coefficient at t^(D+2) divided by the leading auxiliary coefficient at t^D is asymptotic to n²/864.

For every fixed r>0 the ratio of output weighted coefficient norm to the MAG-036 input weighted norm for this monomial is at least r² times the absolute value of this relative coefficient. It is therefore unbounded as n->infinity. This proves that this specific extension of the actual operator is NOT a bounded perturbation in the same MAG-036 analytic spaces at any fixed r. It does not disprove analytic surjectivity, a different auxiliary extension/parameterization, a coupled inverse with loss of radius, or cancellation with the remaining dynamics. The mechanism is the displacement of the high-power arguments S_k: in endpoint parametrization S0/t=cos(theta)+t/12+O(t²) because xy=t²/4+O(t⁴); one cannot simply apply the uniform |cos(theta)|^D estimate from MAG-036. The exact quadratic coefficient proves failure even after the projected sum, not merely for an individual argument. This is a free-column test with higher code coefficient temporarily zero; other choices of free or forced coefficients may compensate it.

## 4. Verification and reproducibility

Executed local /tmp/mag037.py, /tmp/mag037-free.py, /tmp/mag037-symbol.py with SymPy QQ. Exact generator identity, telescoping equality and leading boundary polynomial checked n=8,12,16,20; independent derivative of one-step and fourfold map checked n=8,12. Preliminary run also passed n=6,10,14,18 direct comparisons and leading checks through n=46, but timed out at n=62; no result claimed for that degree. The rational symbolic stencil and its limit evaluated exactly. Finite c_n/b_n at n=8,12,16,20 respectively −425/144, −47/18, −709/288, −1619/720, in exact agreement with the symbolic formula. Larger n=32,64,128,256 values are evaluations of the derived rational formula, not new direct compositions. The signs change between 32 and 64, so small-degree data alone would miss the asymptotic mechanism. [Script](../scripts/MAG-037-exact-code-generator.py) packages the executed finite and symbolic calculations with relative MAG-031 dependency and formula assertions; readback verified; repository wrapper not separately executed. No new complete physical Q jets, trajectory calculations, discrete inverse or nonlinear conjugacy.

## 5. Next bounded direction

Use the exact telescoped discrete generator as the starting point, not a formal logarithm. Investigate a reorganization of the contour/code argument to absorb the displaced endpoints of S_k (possibly in a different analytic parameter, with two-family mixing) or an exact scalar compatibility using the original discrete involutions. Need establish whether the quadratic term can be resummed rather than interpreted as divergence. MAG-036 remains a theorem for its leading-column model; it cannot be extended by a direct small bounded perturbation argument in those norms. Full CHM analytical convergence OPEN.
