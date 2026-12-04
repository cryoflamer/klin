# 248. All-degree principal compatibility structure and degree-thirteen CHM

2026-12-05. PROVEN general homogeneous rank and the structural redundant condition after the exact boundary reduction of 246; PROVEN/FORMAL single-function CHM through coordinate degree 13 with adjusted boundary/interior parameters. VERIFIED rational rank tests degrees 5–25 and exact degree-13 determinant. OPEN all-order cancellation of genuine conditions, convergence, exact CHM. Continuation 245–247; no priority claim, manuscripts/issues unchanged.

## 1. Regularized operator

Keep physical-angle normalization and analytic even boundary K of 246. In independent coordinates (v,V), V=v composed with I_A, I_A exchanges v,V. The exact coordinates w of 244 have w=V+O(2). Write r=q composed with I_A, s=r+q, J={r,q}, E=J-j(s)=v²V² L(v,V), L symmetric. The normalized form gives {V,v}(0)=2. Boundary data, j and b are held fixed during a homogeneous interior correction. A term delta q=c v^a w^(2b), a>=3,b>=1, n=a+2b changes the degree n-1 part of E by
2ac [v^(a-1)V^(2b)+V^(a-1)v^(2b)].
Indeed J= {V,v}(r_V q_v-r_v q_V), q=v+O(2), r=V+O(2); only the derivatives of the new term against the linear parts contribute. j(s) changes only at degree n or higher. Thus the degree m=n-5 part of L changes by
2ac [v^(a-3)V^(2b-2)+V^(a-3)v^(2b-2)].
This is a statement about the homogeneous principal operator, not an all-degree nonlinear solution.

For even n, m is odd: every symmetric monomial pair has one even and one odd exponent. Every pair is in the image (choose the even exponent as 2b-2). No genuine new condition and no kernel in the interior correction.

For odd n, m is even: pairs have both exponents even or both odd. The image is exactly the symmetric even-even sector, and the missing sector is exactly symmetric odd-odd. Number of independent missing pairs M_n=floor((n-3)/4), n>=5 odd (including a diagonal pair counted once). For even n M_n=0. The number of free interior coefficients after compatible solve is M_n for odd n and 0 for even n: the two ordered even-even monomials in the correction map to the same unordered pair, with one nonzero independent contribution per pair. For odd n=2k+5 the domain has k+1 coefficients and the image floor(k/2)+1, so kernel dimension ceil(k/2)=M_n. These are genuine conditions at fixed lower jets and boundary data; previous free coefficients and new K coefficients can affect their RHS. No proof that their sensitivity matrix always has full rank.

## 2. Why the determinant calculation has one additional redundant row

For arbitrary q satisfying exact axis and first-normal boundary data, define p_* = integral_0^s dt/j(t). It is analytic and I_A invariant, with p_*=y+O(2), and {p_*,q}-1=E/j(s). Hence its defect is symmetric in v,V and divisible by v²V² at every order. In degree n-1 the space of such possible defects has dimension floor((n-5)/2)+1. The independent degree-n corrections to p are homogeneous symmetric polynomials P_n(v,V) (equivalently even in x). Their defect is 2 partial_V P_n, an injective linear map: derivative zero implies P_n depends on v alone, symmetry then implies constant, hence zero for n>0. Its image intersects the symmetric divisible space only in zero. Indeed symmetry of partial_V P_n requires partial_V P_n=partial_v P_n, hence P_n proportional to (v+V)^n, whose derivative is not divisible by v²V² unless zero. Dimensions of the two spaces sum to n-1. Thus one of n determinant rows is always redundant for lower-order-compatible boundary data, and the remaining missing dimensions are the M_n odd-odd conditions. The rank of the determinant operator for n>=5 is n-1-M_n: adding q columns contributes exactly the image of the regularized operator modulo the p columns, as follows by differentiating the identity for p_* with respect to the homogeneous q correction. If p already solves all lower degrees, compare to p_*; by induction using the disjoint spaces and the injectivity of the p operator the lower E and p-p_* coefficients vanish. Therefore the defect in the next order indeed lies in the sum just described. This explains the redundant relation observed in 247, but not automatic cancellation of the genuine conditions.

Independent symbolic rank check research/scripts/248-magnetic-compatibility-ranks.py, Python SymPy 1.14.0, degrees 5..25. Exact ranks matched n-1-M_n for every degree. Examples n=9 rank7 M=1; n=11 rank8 M=2; n=13 rank10 M=2; n=15 rank11 M=3; n=25 rank19 M=5.

## 3. Degree 13: two genuine conditions solved

Extend K of 247 by c10 sin^10(theta), and q by corresponding (c10/64)v²w^10 (with the updated b(v)). Retain c6=223/80, c8=1439989/237440, t7=6091/11872. Allow the prior free t9, and the two degree-11 free coefficients t11a,t11b as in the Gauss-Jordan convention of 247. Degree 12 solves without a genuine condition. Degree 13 has three determinant residuals:
base=(-47700475/1329664,-3563356949/24931200,2139432037/14958720).
The columns for (c10,t9,t11a,t11b) are
[[0,195/7,0,0],[16,-204/7,0,0],[-40/3,40/7,0,0]].
Affineness follows because the changing coefficients begin at degree 9 or higher; products of their derivatives start at degree 16>12, and all earlier solves with specified free coefficients are linear. Exact unit evaluations verified the columns; rank and augmented rank both 2. Choosing the degree-11 free values zero gives
c10=4177661533/370406400,
t9=9540095/7408128.
Both genuine conditions vanish; all three determinant residuals zero; direct exact truncated determinant equals 1 through degree 12. Degree-13 free coefficients chosen zero. Do not freeze earlier free values t9=0 from the previous representative. By the exact invariant ansatz and Darboux argument of 245, this gives a local canonical map conjugating the designated reversors to single-function CHM modulo O(14). The exact analytic q uses b determined by the new K and finite interior polynomial. No all-order or convergence result.

## 4. Reproducibility and next step

Local /tmp/klin247.py was available and used to construct /tmp/klin248test.py; the calculation was actually run, SymPy 1.14.0. The first run exposed a QQ conversion TypeError when passing SymPy Rational; corrected to QQ.convert and reran successfully. The saved research/scripts/248-magnetic-degree13.py contains the same computation with a main guard, explicit final assertion, and coefficient printout. It reconstructs the coefficients from exact rational inputs, no expensive state. The independent rank script was also executed. Actual final output (14,[]) and determinant assertion passed. No numerical trajectory or convergence checks.

The next nontrivial step is not just more ranks: M_n grows, so the rank formula alone cannot establish formal solvability. At degree 15 three genuine conditions arise. Test whether sufficiently many earlier freedoms and boundary coefficients can span them, or derive an all-degree mechanism for their nonlinear compatibility. Preserve the distinction between the structural redundant row and the genuine odd-odd sector.
