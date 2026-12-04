# 245. Period-four axes enforce a single CHM code: exact criterion and seventh-order realization

2026-12-05. PROVEN exact necessary and sufficient scalar-invariant criterion for local CHM conjugacy preserving the original two reversors and the designated periodic axis. PROVEN/FORMAL finite seventh-degree CHM realization of the critical golden magnetic lens with a new, nonodd f; VERIFIED independent rational polynomial checks. OPEN exact analytic solution of the scalar equation, convergence, uniqueness, unrestricted conjugacy. Continuation 208, 220, 222, 244. No new high-degree fit; uses the already accepted 244 coefficients.

## 1. The geometric condition missing in GHM

Use R=D=1, rho=sqrt(3)/2, h=1/sqrt(2), X=1/2+x, Y=h(y-1), normalized form omega=dx wedge dy. I_A(x,y)=(-x,y), I_B the reversor of 207. The two physical period-four curves of 208 are Gamma0: |C|=rho and Gamma1: |C-D|=rho, restricted to the lower local branch. I_A swaps them. I_B fixes Gamma1 pointwise (its fixed locus here is X=(1+|C|²-rho²)/2, Y<0). It preserves Gamma0 as a set. These assertions follow directly from the circle equations and reflection in the radius-dependent line of 207.

Suppose p,q are exact local canonical coordinates (dp wedge dq=omega), p invariant under I_A, q invariant under I_B, with p=y+O(2), q=y-x+O(2). Anti-symplecticity forces I_A(p,q)=(p,A(p)-q), I_B(p,q)=(B(q)-p,q). The linear slopes are A'=2, B'=1 at the origin. If additionally q|Gamma0=0, then for z on Gamma1, q(I_A z)=0 and hence A(p(z))=q(z). Since I_B z=z on Gamma1, B(q(z))=2p(z). The restriction p|Gamma1 is a local diffeomorphism (tangent x=-y). Thus B=2 A^{-1} exactly. Conversely a CHM with this identification of the reversors has q=0 on the image under I_A of Fix I_B. This reduces the two-code problem to a single function. The period-four property alone is not asserted to imply q|Gamma0=0 in arbitrary canonical coordinates.

With a=sqrt(2)p, b=q/sqrt(2), f(a)=A(a/sqrt(2))/sqrt(2), f'(0)=1, da wedge db=omega. The map is b'=f(a)-b, a'=2f^{-1}(b')-a. This is exactly 03 with its labels (p_CHM,q_CHM)=(b,a); their ordered two-form is -omega (constant sign normalization explicitly stated). The physical center form is h omega. No change in physical motion or polarity.

## 2. Exact scalar criterion

Write q(z)=Q(v,w²), v,w as in 244, and impose Q(0,w²)=0, i.e. q=v H(v,w²) with H(0,0)=1. This guarantees I_B invariance and q|Gamma0=0 exactly. Let r=q composed with I_A, s=r+q and J={r,q}=det D(r,q) in (x,y). Then J(0)=2 and ds(0)=2dy. A necessary and sufficient condition for existence of the desired p with the specified linear normalization is

{ s, J }=0,

equivalently J=j(s) for a local analytic j with j(0)=2. Proof: necessity follows from s=A(p), {p,q}=1, so J=A'(p). Sufficiency follows because ds!=0 and analytic coordinates (s,q) exist; the bracket identity makes J depend on s alone. Define p=integral_0^s dt/j(t); p is I_A invariant since s is, and {p,q}=1. A is the inverse of that scalar integral. Section 1 then gives I_B with B=2 A^{-1}. This is an exact criterion for the designated reversors and axis, not a proof of existence of H. It reduces the unknown pair to one scalar analytic function of two invariants plus one scalar differential-functional condition. J is automatically I_A invariant since I_A swaps r,q and reverses omega. In (r,q) coordinates the condition is that the area density 1/J depends only on r+q; equivalently the density is constant on each straight anti-diagonal. This gives a geometric target and a practical diagnostic, rather than an arbitrary choice of a coordinate to be held fixed. The bracket condition may also be written {s,J}=0 directly in physical center coordinates with constant normalization. No formal all-order solvability or convergence asserted.

## 3. The accepted pair from 244 already has the axis property

In the table of 244 all pure w^n terms vanish. Thus q is divisible by v EXACTLY (using exact v,w, not truncated radicals). The pair is exactly invariant under its respective reversors and its Jacobian is 1+O(7). The local Darboux correction q_c=integral_0^q mu(p,u)du, omega=mu dp wedge dq, has q_c=q+O(8), preserves q_c=0 on Gamma0 and makes (p,q_c) exactly canonical. It preserves I_A p exactly; I_B q_c=q_c+O(8). Anti-symplecticity in corrected coordinates makes I_A exactly additive and I_B additive through degree 7 (differentiate the second coordinate, determinant -1, then integrate the first-coordinate derivative with respect to p). Evaluating on Gamma1 and its I_A image as in section 1 implies B=2A^{-1}+O(8). Thus 244 actually gives single-function CHM through degree 7, not merely GHM. The correction is an exact local canonical diffeomorphism, the conjugacy identity has O(8) remainder.

On Gamma1, w=0, x=-v/2, y=1-sqrt(1-v-v²/2). The axis restrictions computed through 7 are
p_B(v)=v/2+v²/8+5v³/48+11v⁴/128+107v⁵/1280+263v⁶/3072+1321v⁷/14336+O(8),
q_B(v)=v+v³/6+v⁴/16+3v⁵/32+53v⁶/640+827v⁷/8960+O(8).
Composition A(p_B(v))=q_B(v)+O(8) gives
A(p)=2p-p²+2p³/3-5p⁴/6+11p⁵/15-49p⁶/90+7p⁷/45+O(8).
The normalized CHM code is
f(z)=z-sqrt(2)z²/4+z³/6-5sqrt(2)z⁴/48+11z⁵/120-49sqrt(2)z⁶/1440+7z⁷/720+O(8).
One can take the displayed polynomial itself as the analytic candidate for the finite conjugacy (local invertibility). No exact code at higher order is implied.

## 4. Reconciliation with 220–223

The reciprocal derivative is
1/f'=1+sqrt(2)z/2+sqrt(2)z³/6+z⁴/8-11sqrt(2)z⁵/240+z⁶/6+O(7).
Its even part through degree 6 is 1+z⁴/8+z⁶/6, coinciding with the Taylor expansion of the axis code 220, 1+(cos z-1)²/(3cos² z-1). This is an exact finite coefficient comparison in the stated normalization, not an all-order identity and not a proof of identical physical axis parameterization. The odd part is nonzero; it was set to zero in the fixed candidate of 220. Hence the seventh-order obstruction of 222 to that particular odd f remains valid, but is not a barrier to single-function CHM with a different f. No independent sector correction is required through seventh degree for this new code. The coefficient 7/64 used in 244 is not by itself an invariant; do not assert a causal identity with the sector coefficient of 223.

## 5. Independent check and next step

python research/scripts/245-magnetic-single-code.py. Executed locally, Python/SymPy 1.14.0, QQ bivariate polynomial arithmetic with explicit truncation degree 7. Uses the stored table of 244 as input (does not solve the same linear systems). Constructs I_B independently from its exact reflection matrix in center coordinates. All five output residuals identically zero: jacobian_through_6, I_A_p, I_A_q_code (q+q∘I_A-A(p)), I_B_q, I_B_p_code (A((p+p∘I_B)/2)-q). Also checks absence of pure w terms and normalized f and even reciprocal derivative. No new orbit integration, no convergence proof, no expensive numerical state. No manuscript/issue changes; priority not checked.

Next targeted question: find an exact analytic H(v,w²) such that {s,J}=0 with q=vH. The axis condition is essential; test exact geometric candidates by the scalar criterion instead of another unrestricted high-order fit. A finite polynomial passing seventh degree does not establish exact CHM.