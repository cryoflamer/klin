# 254. Characteristic period representation of the CHM compatibility functional

**Normalization correction (2026-12-05, [Research 257](257-magnetic-complex-separatrices.md)).** The /8 Hamiltonian below is a model with twice the actual scaled leading vector field. The same characteristic curve has actual Hamiltonian value 1/16 and twice the time differential; normalized periods and the kernel/image criterion are unchanged.

2026-12-05. PROVEN exact complex characteristic period representation of ell_D of 250, explicit normalization and its exponential asymptotic. PROVEN analytic kernel/image characterization for the internal linear bracket (using 253). VERIFIED direct complex quadrature and Gamma normalization. OPEN uniform bound on actual boundary amplification eta_D, nonlinear convergence/divergence. Continuation 250–253. No new nonlinear jet calculation, no manuscript/issue changes, priority not checked.

## 1. Characteristic curve and complex time

Use exactly the scaled coordinates of 252–253, H6=X²Y²(X²+Y²)/8, X_H=(H_Y,-H_X), bracket {H,P}=H_X P_Y-H_Y P_X. D denotes polynomial degree, not wall separation. On the complex affine curve C: H6=1/8, choose z=X²/(X²+Y²). A branch at z=1/2 positive real is
X=z^(1/3)(1-z)^(-1/6), Y=z^(-1/6)(1-z)^(1/3).
These formulas give H6=1/8 identically. With t=X/Y, dot t={t,H6}=6 H6/Y²=3/(4Y²). Since t=sqrt(z/(1-z)), the Hamiltonian time differential is
d tau=(2/3) [z(1-z)]^(-5/6) dz.
This is a complex Hamiltonian characteristic, not a closed real physical trajectory of the magnetic billiard.

Choose a fixed Pochhammer contour gamma in the z plane based at 1/2: a positive loop around 0, a positive loop around 1, then the inverse loops around 0 and 1, none enclosing the other branch point. Continue the powers in X,Y along the contour; net windings about both branch points are zero, so the lifted contour on C closes. Its image avoids singularities and is compact. Branch initially positive at the base. The real branch on (0,1) is unbounded at the endpoints.

For even D>=8 and even i in [0,D], put
A_i=(3i+1-D)/6, B_i=(2D+1-3i)/6, A_i+B_i=(D+2)/6.
The monomial X^iY^(D-i) times d tau is (2/3) z^(A_i-1)(1-z)^(B_i-1) dz. The contour integral is
I_i=(2/3)(exp(2 pi i_complex A_i)-1)(1-exp(2 pi i_complex B_i)) Beta(A_i,B_i),
where the imaginary unit is i_complex and Beta denotes Gamma(A)Gamma(B)/Gamma(A+B). To see the contour factor, first take positive real parts of A,B, shrink the loops and sum the straight portions with continued phases; extend in A,B by analytic continuation (fixed contour integral is entire in the two exponents). Both A_i and B_i are nonintegral for even D,i. Their changes from A_0,B_0 are integers, so the factors are identical for all even i. In particular I_0 is nonzero.

The ratio I_(i+2)/I_i=A_i/(B_i-1)=(3i+1-D)/(2D-3i-5) is precisely the recurrence of 250, and I_i/I_0=lambda_i. Therefore for every homogeneous even-even H_D (not necessarily symmetric)
ell_D(H_D)=integral_gamma H_D d tau / C_D, C_D=integral_gamma Y^D d tau,
with ell extended to all even indices as above; on W_D of 250 this is exactly the original functional since edge coefficients vanish.

The real integral over z in (0,1) is generally NOT convergent: for the edge i=4, A_4=(13-D)/6, negative when D>=14. Even at smaller D, the normalization monomial Y^D has A_0<0. One may use Beta by analytic continuation or the compact contour, not a positive real measure. This is important for bounding actual eta_D: sign or positivity estimates on the real curve are unjustified.

## 2. Normalization asymptotics without a fit

Let A_0=(1-D)/6, B_0=(2D+1)/6. Reflection Gamma(A_0)Gamma(1-A_0)=pi/sin(pi A_0) and duplication Gamma(t)Gamma(t+1/2)=2^(1-2t)sqrt(pi)Gamma(2t) with t=(D+2)/6 yield
|C_D|=(8 sqrt(pi)/3) |sin(pi B_0)| 2^((D-1)/3) Gamma((2D+1)/6)/Gamma((D+2)/3).
Here |sin(pi B_0)|=1/2 for D=0,2 mod 6 and 1 for D=4 mod 6. Hence by the Gamma ratio asymptotic
|C_D| ~ (8 sqrt(3 pi)/(3*2^(1/3))) |sin(pi B_0)| 2^(D/3)/sqrt(D)
on each even residue class. In particular |C_D| is comparable to 2^(D/3)/sqrt(D) with absolute positive constants. This normalization estimate is exact as a formula and asymptotic as stated; it does NOT estimate the magnitude of the boundary denominator ell_D(B_D polynomial) of 250. The notation C_D avoids confusing the normalization with that polynomial.

## 3. Analytic period operator and exact internal kernel

Let W be analytic germs H at (0,0), symmetric under X<->Y, even separately, divisible by X^4Y^4; their homogeneous components are H_D in W_D. Let P be analytic germs odd separately, antisymmetric under exchange, divisible by X^3Y^3 (their components are the internal generator spaces of 250). These spaces refer to the fixed critical H6, not the full nonlinear return.

For complex r sufficiently small define
Pi(H)(r)=integral_gamma H(r X,r Y) d tau
using the same fixed lifted contour at H6=1/8. Its compactness ensures uniform convergence of the Taylor series on the contour for all sufficiently small r, so this is an analytic even germ vanishing to order at least 8. Termwise integration yields
Pi(H)(r)=sum_(D even>=8) C_D ell_D(H_D) r^D.
It is a single analytic function encoding all the linear compatibility conditions, with no infinite collection of contour choices. Along the contour, d/d tau P(rX,rY) = -r^(-4) {H6,P}(rX,rY) by homogeneity of H6; for r=0 use the power series. Closedness implies Pi({H6,P})=0.

Conversely if Pi(H)=0, then ell_D(H_D)=0 for every D because C_D!=0. For D=8,10 this implies H_D=0. In all higher degrees solve the internal equation by 250 and use the uniform bound of 253 (max independent monomial coefficient norm, bound <=2/3 in scaled coordinates) to obtain the unique homogeneous P_(D-4). Analytic H has a coefficient estimate ||H_D||<=M R^(-D) for some M,R>0 by Cauchy on a smaller polydisk. The bound gives ||P_(D-4)||<= (2/3) M R^(-D); only linearly many monomials per degree, hence the series for P converges on each smaller polydisk. Termwise differentiation there proves the analytic identity {H6,P}=H. Uniqueness in the specified generator space follows from the homogeneous injectivity of 250. Thus
ker Pi = image of {H6, .} on the specified analytic generator space.
This establishes an analytic (not merely formal) linear cohomological solvability criterion. It requires no assertion that the nonlinear series in 250 converges.

Pi is also onto the space of analytic even one-variable germs of order >=8. Given E(r)=sum e_D r^D, take H_D=e_D M_D/(C_D ell_D(M_D)), where M_D=X^4Y^(D-4)+X^(D-4)Y^4 for D>8 and M_8=X^4Y^4. The factor ell_D(M_D)=2 lambda_4 for D>8 (lambda_4 for D=8) is nonzero, bounded away from zero: lambda_4=(1-D)(7-D)/[(2D-5)(2D-11)] tends to 1/4 and has no zeros at allowed degrees. The C_D asymptotic and exponential coefficient bound for E imply convergence of H. This yields an analytic direct description of the one-dimensional-per-degree obstruction; the section is not a CHM boundary-code section.

## 4. What remains for the magnetic code

At a homogeneous stage the actual code correction is
eps_D=ell_D(H_D)/ell_D(B_D polynomial)=integral_gamma H_D d tau / integral_gamma B_D polynomial d tau.
This has an interpretation as matching complex characteristic periods of residual and boundary response. Internal generators cannot change this period. This equality is not an assertion about the exact nonlinear characteristic curve, its periods, or periodic orbit action of the original magnetic map.

The normalizer C_D cancels in this quotient; its asymptotic alone cannot bound eta_D of 253. No asymptotic estimate of actual residual periods relative to the periods of B_D has been established. In fact the edge polynomial forcings used in 251 continue to show that one cannot prove a uniform bound on eta_D for arbitrary W_D by this representation. Need analyze the actual nonlinear residuals, possibly via the discrete action 219, in this period representation. In particular one may not assume that the formal residual series along the whole induction already defines an analytic germ when applying Pi. This is a genuinely analytic result for an input analytic H and the fixed linear equation, not a proof of convergence of CHM conjugacy.

## 5. Verification

Executed local /tmp/klin254/period.py at 55 decimal places using mpmath, direct quadrature with explicit branch tracking, base 1/2, loop radii 1/4, positive loops around 0 and 1 then negative loops. Integrand excludes the common 2/3 in the numerical period routine; include it for C_D. Checked all independent indices 4,6,...<=D/2 for D=8,10,12,14,16,18,24,32 versus exact Fraction recurrence. Maximum absolute normalized discrepancy 1.464288273e-55; maximum relative magnitude discrepancy versus Beta formula 5.505725645e-55. Independently checked the Gamma normalization formula against Beta for D=8,10,12,14,16,18,24,32,64,128,256, tolerance 1e-50. The repository script combines the two executed calculations (minor formatting only). Selected normalized |C_D| sqrt(D)/2^(D/3) values: D=32 3.26117115774; 64 6.51022253779; 128 3.25200913587; 256 6.50088063472. This numerical calculation verifies the representation, not a rigorous numerical error enclosure; analytic derivation is independent. No orbit tracing, no new jet or expensive computational state. Previous checkpoints unchanged.

Next: use the period projection of the actual nonlinear residual, rather than the generic edge forcing or an indefinite jet fit. Seek a bound on its scalar boundary response, or identify an exact scalar equation from the discrete magnetic action. Convergence of full formal CHM remains open.
