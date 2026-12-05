# 257. Complex formal separatrices and parabolic residue; correction of scaled normalization

2026-12-05. PROVEN existence and uniqueness of the two formal complex invariant branches with the specified nonreal tangent directions, for the exact magnetic return and for the formal CHM code with the accepted low jet. VERIFIED independent exact compositions, branch invariance through computed orders, equality of the one-dimensional fixed-point index. CORRECTION to the scaled leading Hamiltonian and derived internal generator magnitudes in 252–254. OPEN analyticity of either branch, sectorial matching, actual Stokes/horn invariants, convergence or divergence of the formal CHM itself. No new full CHM jet, no manuscript/issue changes, no priority claim.

## 1. Exact physical return and formal branch uniqueness

Use physical center coordinates C=1/2+x+i(y-1)/sqrt(2) at R=D_wall=1, rho=sqrt(3)/2. Complexification means independent complex x,y, not taking absolute values or complex conjugation of complexified variables. Use the exact algebraic formulas of 215, with the local analytic square-root branch:
s=(1/2-x)^2+(1-y)^2/2,
c=(s+1/4)^2/(2s)-1,
k=(s+1/4) sqrt((4s-(s+1/4)^2)/2)/s,
F=(c(1/2-x)+k(1-y)/2-1/2, -k(1/2-x)+c(1-y)+1).
T=F^4. Independent exact composition reproduces
T-id=(a_5,b_5)+O(6),
a_5=x^4y/8+x²y³/4-3y^5/8,
b_5=3x^5/8-x³y²/4-xy^4/8.
Blow up y=x z. Writing a(z)=a_5(1,z), b(z)=b_5(1,z),
x'=x+x^5 a(z)+O(x^6),
z'=z+x^4[b(z)-z a(z)]+O(x^5),
b-z a=3(1-z²)^2(1+z²)/8.
At z=i, a=-i/2, (b-z a)'=3i. For a formal graph y=g(x)=ix+sum_(k>=2) g_k x^k, invariance is T_2(x,g)=g(T_1(x,g)). Changing g_k by delta changes the first new residual coefficient (degree k+4) by
delta [b'(i)-i a'(i)-k a(i)]=delta i(k+5)/2.
Higher unknown coefficients do not enter that residual: T-id begins in degree 5, and the order-zero difference g-g cancels exactly. Degree 5 vanishes by b(i)=i a(i). This proves by induction existence and uniqueness of the formal graph to all orders; conjugate coefficients give the branch with slope -i. Neither analyticity nor a physical real orbit is asserted. Since F commutes with T and its linear part (-y,x) preserves each complex tangent line, F itself preserves each formal branch by uniqueness. I_A reverses T and maps one branch to the other; together with reality this gives g(-x)=conj_coeff(g)(x), odd coefficients imaginary and even coefficients real.

Actual exact QQ_I coefficients g_k, k=2..11:
0,-11i/8,47/16,831i/128,-939/64,-35433i/1024,85551/1024,6715411i/32768,-2088155/4096,-335653073i/262144.
Invariance asserted through degree 15 after the degree-11 update.
Restricted return with parameter t=x:
T_mag(t)=t-i t^5/2+3t^6/4+23i t^7/16-21t^8/8+(-5/8-1165i/256)t^9+O(10).

## 2. Independent CHM computation

Use scaled CHM coordinates X,Y, related to the original unscaled CHM coordinates by X_old=X/sqrt(2), Y_old=Y/sqrt(2). Their linear relation to the physical center variables above is X=y-x,Y=y+x (orientation sign as in 245). Hence the corresponding slope is Y=-i X. The scaled code f_sc(t)=sqrt(2) f(t/sqrt(2)) has reciprocal derivative H_geom(t/sqrt(2))-integral_0^t K(u/sqrt(2))du from 246. Use the accepted K coefficients through sin^10 (248), reconstruct f_sc through degree 13 by rational series. This is a finite analytic representative, not the exact all-order code, and is sufficient for the computed return invariant. The first coefficients are t-t²/4+t³/12-5t⁴/96+11t⁵/480-49t⁶/5760+7t⁷/5760+467t⁸/129024-28837t⁹/5806080. Compute F_f=(U,U-X-Y) with f_sc(U)=f_sc(X+Y)-f_sc(X) by series reversion and compose four times, independently of the magnetic composition. Result:
T_chm-id=(X^4Y/8+X²Y³/4,-X³Y²/4-XY^4/8)+O(6).
For the graph slope -i the same leading-response argument yields -i(k+5)/8, nonzero for all k>=2. Consequently the full formal code (whether or not convergent) has a unique such formal branch. The computed branch coefficients through degree 9 for this representative are
-i/2,-13i/48,-i/96,71i/1536,10241i/46080,50956363i/136765440,93836543i/273530880,5458678903i/15755378688
(k=2,...,9; linear coefficient -i). Exact invariance checked through degree 13. CHM reflection (X,-Y) and reality imply its coefficients are purely imaginary. Restricted return with t=X:
T_chm(t)=t+i t^5/8+13i t^7/384-i t^8/64+(-5/128+995i/36864)t^9+O(10).
No t^6 term. The one-dimensional parameters in the two models are different; raw Taylor coefficients are not invariants.

## 3. Parabolic fixed-point index

For a formal germ T(t)=t+a t^5+O(6), a!=0, set ind(T)=Res_(t=0) dt/(t-T(t)), and iterative residue resit(T)=5/2-ind(T). The index is invariant under invertible formal reparameterization: replacing t by h(t) changes the pulled-back meromorphic differential to h'(t)dt/(h(t)-h(T(t))); Taylor expansion in T(t)-t shows its difference from dt/(t-T(t)) is a regular formal differential. Thus their residues agree. The result is valid whether or not the formal graph is analytic.

Exact series inversion of the two independently computed restricted returns yields
ind(T_mag)=ind(T_chm)=5/2-73i/64,
resit=73i/64.
The conjugate branches have conjugate indices. This confirms a one-dimensional formal invariant of the accepted magnetic CHM normalization; equality is expected from the formal theorem 250 and is not an additional proof of analytic conjugacy. A one-dimensional index does not determine the analytic conjugacy class. No horn maps, sectorial transitions or Stokes constants have been computed. In particular it would be invalid to compare such analytic data of an arbitrary finite truncation of f with the exact physical map as a proof for the unknown full code.

## 4. Correction of constant scaling in 252–256

The physical fifth-order vector field above transforms under X=y-x,Y=y+x precisely to the CHM vector printed in section 2. With the constant coordinate bracket and X_H=(H_Y,-H_X), it is generated by
H6_sc=X²Y²(X²+Y²)/16,
NOT by X²Y²(X²+Y²)/8 as labeled in 252–253 and then used as a model in 254–256. The unscaled formula H6_old=X_old²Y_old²(X_old²+Y_old²)/4 in 215 and 250 is CORRECT: scaling the coordinates by sqrt(2) gives the factor 1/16 in the scaled coordinate Hamiltonian. The scaled vector explicitly displayed in 250 is also correct.

For actual scaled magnetic normalization the internal operator coefficients in 252–253 must be divided by 2, so the actual P generators at fixed return residual and epsilon are twice the stored P in 252. The boundary response B_D itself, computed independently from the code variation, is unchanged; so are ell, epsilon, H_D, eta_D, the new predicted c14 and the earlier exact code checks. Actual amplification max(|epsilon|,||P||)/||H|| becomes 0.1343395834,0.0988140008,0.5697720667,0.4406231064 for D=12,14,16,18 respectively; still <1 in all four examples, but earlier numerical values were underestimated by a factor 2. The stored results JSON is retained as the originally calculated /8 model; for actual internal generator coefficients multiply its P entries by 2. The internal upper bound A_D in 253 doubles (still O(D^-1/2)); the worst-case norm should be recalculated with the actual bracket rather than mixing scales. The proof of stable internal inversion and the scalar projection criterion remain valid with these constants corrected. The scaled 1/8 model used in 254–256 is mathematically legitimate in itself, but has twice the true leading vector field. On the same characteristic curve X²Y²(X²+Y²)=1 the true H6_sc=1/16 and its time differential is twice the one in 254. Ratios defining ell and epsilon are unchanged; the analytic kernel/image theorem is unaffected by the nonzero constant. The autonomous moving-cycle identity and model counterexample in 255–256 hold with the model stated there and do not claim to use the exact magnetic map. A constant time rescaling also preserves the possibility of the model discrete divergence (not evidence of physical divergence). No alteration to the unscaled formal argument of 250, and no assertion that the previous convergence problem is solved.

## 5. Verification

Executed /tmp/klin257.py (SymPy 1.14.0 QQ and QQ_I, total degree 15) and /tmp/klin257chm.py (degree 13). Both compositions completed; all graph invariance assertions passed. Repository copies have only minor comment/unused-variable cleanup, not separately rerun. Independent short symbolic substitution confirmed the linear responses i(k+5)/2 and -i(k+5)/8 for symbolic k and the transformed physical fifth vector equals the CHM vector. No numerical orbit integration, no Stokes estimates or new expensive numerical state. The exact finite coefficients are printed by the scripts and recorded above.

Next: obtain actual sectorial parabolic curves of the exact physical map and study their matching. The restriction on a formal curve gives a concrete one-dimensional parabolic problem. Analyticity of its formal graph is an independent question; the finite computed coefficients and index cannot determine it. The formal CHM target has the same residue; its analytic sectorial invariants cannot be compared conclusively without control of the full code. Avoid indefinite high-order fitting as a substitute for a convergence or divergence proof.
