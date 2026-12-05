# 256. Exact transverse discrete cohomology and a divergence counterexample

**Normalization correction (2026-12-05, [Research 257](257-magnetic-complex-separatrices.md)).** The /8 Hamiltonian in the model calculation below is twice the actual scaled leading magnetic return; the model identities remain valid as stated, but do not use it as the actual scaled leading Hamiltonian.

2026-12-05. PROVEN exact transverse-layer solvability criterion for the magnetic return, with axis-fixing Hamiltonian generators; PROVEN explicit analytic discrete forcing with a formal but no analytic solution for the time-one map of the leading H6, even in the symmetry class of 250. VERIFIED finite symbolic identities and exact Bernoulli coefficients. OPEN whether the actual magnetic-to-CHM forcing has the exceptional compatibility required for analytic solvability; convergence/divergence of CHM conjugacy itself remains OPEN. Continuation 253–255. No manuscript, issue or accepted checkpoint changes; no priority claim.

## 1. Exact transverse equations for the physical return

Use unscaled physical angle x=phi and y=p0=[S_1(phi,psi)-S_1(phi,0)]/c of 220 (S is the calibrated magnetic action of 219). Form dx wedge dy. The horizontal and vertical axes correspond to the two period-four families. T=F^4 fixes them pointwise; its horizontal shear is s(x)=c S_axis(x)/B(x), since dy/dpsi=B/c on psi=0. By 219–220 at the critical field R=D_wall=1, rho=sqrt(3)/2,
s(x)=4(cos x-1)^2/(3 cos² x-1)=x^4/2+2x^6/3+121x^8/160+25223x^10/30240+O(x^12).
This is the canonical shear in this particular chart, not the shear S_axis in the two impact angles or the scaled coordinates used in section 3.

For any analytic symplectic map fixing the horizontal axis with shear s, the exact expansions in y are
T_1=x+s(x)y+O(y²), T_2=y-s'(x)y²/2+O(y³).
Indeed the derivative matrix on the axis is [[1,s],[0,1]], and if the quadratic transverse term of T_2 is b(x)y², det DT=1+(s'+2b)y+O(y²) gives b=-s'/2. Here the O notation concerns transverse power, with analytic coefficients in x.

For the exact difference operator Delta_T A=A composed with T-A, if A=a_k(x)y^k+O(y^(k+1)), then
Delta_T A=[s a_k'-(k/2)s' a_k] y^(k+1)+O(y^(k+2)).
Higher coefficients of A cannot affect this layer. For an axis-fixing canonical generator take A divisible by x²y², up to an irrelevant constant (its gradient vanishes on both axes). Write A=sum_(k>=2) a_k(x)y^k, a_k divisible by x². At step k subtract Delta_T of the already determined lower layers from G, calling the coefficient of y^(k+1) of the resulting forcing g_(k+1). The equation for a_k is then exactly the displayed first-order ODE. This recursion uses the exact map, not an autonomous approximation. Vanishing of G through transverse order 2 is necessary at the start. Solving horizontally does not enforce all conditions on the other axis or any additional reversor symmetry.

Write s=x^4 sigma(x), sigma(0)=1/2, choose an analytic branch of sigma^(k/2). Put a_k=x^(2k) sigma^(k/2) b_k. The equation is
b_k'=x^(-2k-4) sigma^(-k/2-1) g_(k+1).
For analytic g and k>=2 an analytic a_k divisible by x² exists iff:
(i) g_(k+1) divisible by x^5;
(ii) [x^(2k+3)] sigma^(-k/2-1) g_(k+1)=0.
The first follows from the ODE on a_k divisible by x². The second is precisely the vanishing Laurent residue of b_k'. Conversely integrate the Laurent series termwise if the residue vanishes; multiplication by x^(2k) sigma^(k/2) gives an analytic a_k divisible by x². Its full formula is
a_k=sigma^(k/2) [C_k x^(2k)+sum_(j>=5,j!=2k+3) ([x^j](sigma^(-k/2-1)g))/(j-2k-3) x^(j-3)].
The nonzero denominators are integers with magnitude >=1. For each fixed k convergence in x follows by analytic multiplication on a small disk where sigma is a unit and coefficient estimates; C_k is the free homogeneous solution. This is a necessary and sufficient *single layer* criterion, not an analytic theorem for the full series in y. The earlier C values can affect later residues. Uniform bounds in k, all other axis/reversor constraints, and any actual forcing from changing f remain to be handled.

For k=2, g_3=sum g_j x^j, condition (ii) is g_7=(8/3) g_5. For k=3, on the new residual after lower layers have been subtracted, g_9-(10/3)g_7+(1151/288)g_5=0. In both cases g_j denote the x coefficients of the corresponding transverse layer, not homogeneous total-degree coefficients. These are concrete necessary constraints for the actual map under the axis-fixing condition; no assertion that the actual magnetic-to-CHM variation has been tested against them.

## 2. Why the continuous analytic inverse does not settle the discrete problem

Even if every continuous period obstruction from 254 vanishes for an analytic forcing, replacing the Hamiltonian derivative by a finite difference can destroy convergence. A particularly strong counterexample needs no generic nonintegrable map: it already exists for the exact autonomous time-one map of our leading Hamiltonian. This separates a genuine discrete obstruction from the linear conditioning estimates of 253 and the moving-period construction of 255.

## 3. Exact counterexample in the appropriate symmetry class

Return to the rational scaled coordinates X,Y of 252–255. H6=X²Y²(X²+Y²)/8, L=X_H6 dot gradient={.,H6}, phi^t=local Hamiltonian flow, T0=phi^1. This is a model map, NOT the physical T or the exact CHM return. Let
A0=X³Y⁵-X⁵Y³.
It is odd in each coordinate and antisymmetric under their interchange, so its flow fixes the axes and commutes with the linear anti-symplectic reversors S,T of 250. Define the analytic forcing
G(z)=(L A0)(phi^(1/2) z).
In the time-centered coordinates w=phi^(1/2) z the exact equation becomes
A(phi^(1/2) w)-A(phi^(-1/2) w)=L A0(w).
The right side has the symmetric even-even parity and X^4Y^4 divisibility of W_12; the operator maps odd/antisymmetric generators to the same reversor-invariant centered forcing class. Time-center and geometric midpoint are different analytic coordinates on the same graph. The former is chosen only to expose the obstruction, not assumed available for the real magnetic map.

Formally the centered operator is 2 sinh(L/2); L raises total degree by 4. Consequently
A_form = [L/(2 sinh(L/2))] A0
= sum_(j>=0) B_(2j)(1/2)/(2j)! L^(2j) A0,
where B_n(t) are Bernoulli polynomials. This formal generator has the appropriate symmetries (L reverses the parity under each linear reversor, its even powers preserve it) and axis divisibility; each L raises both separate monomial exponents by at least one. It satisfies the discrete equation coefficient by coefficient. The continuous time-centered forcing L A0 is in the exact analytic internal image of 254 (sign convention of L opposite to {H6,.}), so its linear characteristic period vanishes.

To demonstrate genuine divergence restrict to the complex invariant line X=iY, Y=t. It lies on H6=0 and is invariant under the vector field, because on it dot Y=i t^5/4 and dot X=i dot Y. Thus
L_line=(i/4)t^5 d/dt,
phi^s_line(t)=t (1-i s t^4)^(-1/4),
A0_line=-2i t^8, (L A0)_line=4t^12.
For k>=0,
L_line^k (-2i t^8)=-2i^(k+1)(k+1)! t^(8+4k).
Using B_(2j)(1/2)=(2^(1-2j)-1) B_(2j), the coefficient of t^(8+8j) in A_form restricted to the line has magnitude
c_j=2(2j+1)|1-2^(1-2j)| |B_(2j)|
=4(2j+1)(1-2^(1-2j))(2j)! zeta(2j)/(2 pi)^(2j), j>=1.
By Stirling, c_j^(1/(8+8j)) ~ (j/(pi e))^(1/4) -> infinity. Hence the restricted formal series has zero radius of convergence. This also displays Gevrey order 1/4 in this transverse complex variable (factorial at indices spaced by 8; not a Gevrey bound for the actual magnetic series).

No alternative analytic A can solve the equation even without imposing symmetry or axis divisibility. The difference of any two formal solutions, restricted to the line, is invariant under phi^1_line. A nonconstant formal series with first nonconstant term a t^m, m>0, has leading change a m i t^(m+4)/4 !=0; thus the only invariant formal germs on the line are constants. Any analytic two-variable solution would restrict to an analytic one-variable solution with exactly the divergent nonconstant coefficients just computed, a contradiction. This is an exact analytic forcing with formal solvability and no analytic solution, not merely evidence from a finite coefficient table. It refutes a general inference from the continuous period criterion or the formal discrete solution to analytic solvability. It does NOT prove divergence of the magnetic CHM: its actual forcing is special and has not been identified with this example.

Equivalently on the complex line the coordinate u=1/(i t^4) obeys phi^s:u->u-s. The forcing is a multiple of u^(-3). The centered difference is a translation difference; the Bernoulli coefficients arise from inverting that difference rather than a derivative. This isolates a potential source of additional analytic obstructions (sectorial matching/Stokes data), not a calculated Stokes invariant of the real magnetic system.

## 4. Checks

Actually executed /tmp/klin256.py with SymPy 1.14.0; saved arithmetic in research/scripts/256-magnetic-discrete-cohomology.py. Checked invariant-line identities, symmetry of L A0, iterated derivative formula for k=0..8, formal centered inversion to operator degree 16, and direct binomial substitution of both half-time maps through degree 76 on the invariant line, exactly. Verified physical shear expansion and the two residue conditions on polynomial test generators, exact rational/algebraic arithmetic. Evaluated exact Bernoulli coefficient magnitudes and converted their roots only for display at j=1,2,4,8,16,32,64,128,256; roots at j=8,32,128,256: 1.07916219,1.42286081,1.97758437,2.34545079. No costly numerical state, no new physical trajectory simulation. No claim that the full cohomology of the physical T has been solved or that its formal CHM diverges.

Next: investigate whether the actual difference forcing from the magnetic action and the code variation of 255 is an exceptional analytic coboundary, for example by examining complex invariant/separatrix branches and sectorial solutions of the discrete difference equation. The model divergence result makes it important not to infer convergence even if eta_D of 253 stays bounded. Before pursuing expensive higher jets, test actual discrete analytic obstructions, not arbitrary model forcing.
