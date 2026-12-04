# 251. Real conditioning of the all-order magnetic CHM compatibility operator

2026-12-05. PROVEN exponential upper bound and exponential lower bound (up to a polynomial factor) for the inverse homogeneous operator of 250 in the maximum monomial coefficient norm. PROVEN the associated degreewise linear inverse acts on analytic germs with a fixed radius loss, but cannot have an arbitrarily small radius loss in this coefficient scale. VERIFIED 3969 exact basis solves through Hamiltonian degree 256. OPEN convergence or divergence of the nonlinear formal CHM constructed in 250; no claim of analytic equivalence. Continuation 250, no new high-order nonlinear jet fit. No manuscript/issue changes, priority not checked.

## 1. Definitions and normalization

D is the even polynomial degree (not wall distance), D>=8. Keep the critical golden geometry and the nonzero quadratic code coefficient alpha=-sqrt(2)/4 of 250. H6=X²Y²(X²+Y²)/4. The operator from 250 is M_D(P,eps)={H6,P}+eps B_D, where B_D has monomial coefficients 8alpha (i-2)(D-2-i) binom(D,i)/(D(D-1)), even 4<=i<=D-4. P is a linear combination of X^aY^b-X^bY^a with a<b odd >=3, a+b=D-4. The target W_D is symmetric even-even, divisible by X^4Y^4. Its independent coefficients are h_i for i=4,6,...,i<=D/2. Use maximum coefficient norm for P, max(|eps|,||P||) for the domain and maximum coefficient norm for W_D. This is one specified norm; changes of degree-dependent basis or analytic scale can alter the conditioning. The script uses alpha=1 (only a degree-independent scaling of the boundary column).

The annihilator weights lambda_i of 250 are lambda_0=1, lambda_(i+2)/lambda_i=(3i+1-D)/(2D-3i-5), symmetric lambda_i=lambda_(D-i). Let ell(h)=sum over all even 4<=i<=D-4 lambda_i h_i (independent coefficients counted twice except the central one). Denote W_int=sum lambda_i(i-2)(D-2-i) binom(D,i) over these same indices. Then eps=ell(h)/ell(B_D), ell(B_D)=8alpha W_int/[D(D-1)]. W_int !=0 by 250. Once eps is found, g=h-eps B_D determines P uniquely.

## 2. Exponential upper bound: arithmetic denominators and triangular solve

Write d=D/2. Using products of integers u_r=1-D+6r (0<=r<d), lambda_(2j)=prod_{r=0}^{j-1}u_r / prod_{r=d-j}^{d-1}u_r. All nonzero odd, absolute values <=2D. If D=1 mod 3, divide all u_r by 3 (same number of factors in numerator/denominator); the new step is 2. Otherwise no u_r is divisible by 3. For every prime p that can appear in a reduced denominator the resulting progression has step coprime to p. In any two contiguous segments of equal length, the counts divisible by p^k differ by at most one, since the residue class occurs periodically once per p^k terms. There are no factors divisible by powers p^k>2D. Hence the denominator of every lambda_i divides Lambda_D=lcm(1,...,2D). This also bounds the common denominator of W_int; no uncontrolled product of rational denominators is needed. Since W_int is nonzero, |W_int|>=1/Lambda_D.

For completeness LCM(1,...,N) <= 8^N: put m=ceil(N/2). Each prime power in (m,N] contributes one prime factor to LCM(N)/LCM(m), and that prime divides binom(N,m) by the factorial valuation formula at the corresponding power. Thus LCM(N)<=2^N LCM(m); iteration down to 1 has sum of exponents <=2N+ceil(log2 N)<=3N. This elementary bound suffices, not a sharp prime-number estimate.

The ratio formula and symmetry give |lambda_i|<=1: for i<D/2 with i+2<=D/2, |3i+1-D|<=2D-3i-5, positive denominator. Reflection covers the other half. Thus |ell(h)|<=D||h|| and |eps|<=D²(D-1)Lambda_D ||h||/(8|alpha|). Also ||B_D||<=16|alpha| 2^D, so ||g|| is at most an exponential times ||h||, absorbing polynomial factors.

In the independent basis put p_i equal to the coefficient of P_(i-1,D-3-i), for i=4,6,... excluding the last independent target index. The triangular equations are g_i=d_i p_i+e_(i-2)p_(i-2), d_i=(D-3i-1)/2, e_i=(2D-3i-5)/2, p_2=0. The final row is g_last=(1+indicator(2 last=D))e_(last-2)p_(last-2); the factor 2 on the central diagonal comes from reflection. This row is automatically compatible when ell(g)=0. All |d_i|>=1/2. In a chain of k recurrence ratios, the numerator factors |2D-3i-5| are <=2D. The denominator integers |D-3i-1| are nonzero, each absolute value repeats at most twice; their product is at least floor(k/2)! ceil(k/2)!. Therefore the ratio product is at most (4D)^k/k!, and the explicit triangular recurrence yields ||P||<=2 exp(4D)||g||. Combining bounds proves there exists a fixed C>1 such that ||M_D^(-1)||<=C^D for every even D>=8. No dependence on high-order fitted jets enters this estimate.

## 3. Exponential lower bound: a unit edge forcing

For D>=24 choose h=X^4Y^(D-4)+X^(D-4)Y^4. Its norm is one, and ell(h)=2lambda_4>=1/4 (the two initial weight ratios have absolute values >=1/2 and >=1/4 respectively and their signs are both negative).

Put j0=floor(D/12), i0=2j0. For 0<=i<i0 the recurrence has |lambda_(i+2)/lambda_i|<=(D-1)/(2D-5)<=2/3. Hence for i0<=i<=D-i0, |lambda_i|<=(2/3)^j0 by monotonicity up to the midpoint and symmetry. For the two tails use |lambda_i|<=1. Their binomial sums each are at most [(6/5)5^(1/6)]^D, since sum_{i<=D/6} binom(D,i) <= (1/5)^(-D/6)(1+1/5)^D. Let Q=2(2/3)^(1/12), which exceeds (6/5)5^(1/6). The middle binomial sum with weights is at most (3/2)Q^D, so |W_int|<=4D² Q^D. Consequently |ell(B_D)|<=64|alpha|Q^D and |eps|>=Q^(-D)/(256|alpha|) for this h.

Take the largest even index i_c<=D/2 (so i_c=D/2 or D/2-1); binom(D,i_c)>=2^(D-1)/(D+1) by the central maximum and its adjacent ratio. Both (i_c-2) and (D-2-i_c) are >=D/4. Therefore |B_D,i_c|>=|alpha|2^D/[4(D+1)]. The forcing h has zero coefficient there. Thus the required bracket coefficient has modulus at least (2/Q)^D/[1024(D+1)]. Each row of the internal bracket operator has at most two contributing basis columns, each coefficient bounded by 2D (including diagonal doubling). Hence
||P|| >= (3/2)^(D/12)/[4096 D(D+1)].
In particular ||M_D^(-1)||>=c (3/2)^(D/12)/D² with c fixed positive. This is a worst-case forcing, not a claim that the magnetic nonlinear recursion actually generates this h or produces diverging coefficients.

## 4. Meaning for convergence

Together the bounds prove that the inverse of the linear homogeneous compatibility operator has exponential rather than factorial-scale growth, and that an exponential lower bound is unavoidable in the specified unweighted monomial coefficient norm. The degreewise linear inverse maps an analytic residual germ to analytic P and one-variable code corrections with a fixed loss of radius: if input coefficients bounded by A R^(-D), the output is bounded by A(C/R)^D (degree shifts -4 for P, -2 for code absorb constant powers of the radius). Conversely, for the same coefficient scale, no uniformly bounded inverse from radius R to radius r with r/R>(2/3)^(1/12) is possible: apply the unit edge forcing times R^(-D) at a single degree and use the preceding lower bound. This is a statement about this particular scale and block operator, not all possible adapted norms. A fixed fractional loss at every step of an infinite iterative proof would shrink the radius to zero. Thus the elementary estimate alone does not give a convergent nonlinear normalization; it also does not prove divergence. Need exploit actual correlations of magnetic residuals, an adapted function space with controlled cumulative loss, or a different analytic construction. Do not mistake formal 250 for analytic existence or infer divergence merely from a worst-case inverse norm.

## 5. Exact checks

Executed /tmp/klin251.py, saved as research/scripts/251-magnetic-compatibility-conditioning.py; Python standard library Fraction (exact rationals), no external packages, deterministic. For even D=8..256, verify weight bound, common denominator divisibility and nonzero W_int. Solve every independent basis forcing by explicit recurrence and exact last row assertion (3969 solves, 125 degrees). Accumulate exact absolute row sums to get induced infinity norm, convert only the reported logarithms to float. Unit alpha=1 for script. For unit edge forcing, and full inverse:
D, log2|eps|, log2||P||, log2||M_D^(-1)||:
16, -9.97991101378556, 0.7649228237139862, 1.065988163550168
32, -18.867250623137693, 7.559440809414625, 8.200818510268356
64, -32.433012386351514, 25.15328781541291, 25.979258666659277
128, -67.32406992865725, 53.361515346765515, 54.275785472739614
256, -120.73361505298502, 126.9835012011959, 127.94094073896781.
All assertions passed. No fit or extrapolation used in the proofs. No new expensive state or physical trajectory computation. Local previous scripts are present; no modification of accepted checkpoint 249.

Next: investigate the projection ell_D of the actual nonlinear residual before applying the inverse, and whether the large edge-forcing amplification cancels systematically. Alternatively try an analytic formulation in coordinates adapted to the characteristic directions of H6. Do not repeat increasingly large unrestricted jet fits as a purported convergence proof.
