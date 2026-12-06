# MAG-034. Точне аналітичне обернення об'єднаного неперервного оператора H4+H6

2026-12-06, #50, окремий скінченний крок за запитом автора. PROVEN: axis-pointwise analytic noncanonical flattening of H4+H6, exact Jacobian, bounded angular inverse after a diagonal projection in the new chart; impossibility of an axis-pointwise canonical flattening to H4. VERIFIED: symbolic Jacobian identity, five QQ resummed model tests through forcing degrees 16–40. OPEN: compatibility of the diagonal correction with the actual functional-code direction, discrete coboundary and full CHM convergence. Вихідний HEAD ad1ad35d956ace3e22c325694b56e07195bd99ba. #9/#10, checkpoint 263 незмінні; D30 не компенсовано. Зовнішній пріоритет не перевірено.

## 1. Exact flattening preserving physical axis values

R=D_wall=rho=1, scaled canonical chart of MAG-030–033, κ=-2/9. Use the polynomial continuous model H=H4+H6=(κ/2)x²y² A, A=1+(x²+y²)/12. Set B=1+x²/12, C=1+y²/12. Analytic fourth-root branches equal to 1 at origin:
χ:(x,y)->(u,v)=(x(AC/B)^(1/4),y(AB/C)^(1/4)).
Then uv=xy sqrt(A), hence H=(κ/2)u²v² exactly. χ commutes with independent sign changes and swap, fixes both axes pointwise and is tangent to identity. Analytic inverse exists on a sufficiently small complex neighborhood by inverse function theorem. No assumption about convergence of the actual physical return logarithm.

Let Jχ=det Dχ. By factoring the two multipliers out of the rows of the Jacobian and using their logarithmic derivatives:
Jχ=sqrt(A) [1−x²y²(x²+y²+24)/((x²+12)(y²+12)(x²+y²+12))].
In particular Jχ(0)=1, Jχ(x,0)=sqrt(B), Jχ(0,y)=sqrt(C). The factor in square brackets is not the full Jacobian: the prefactor sqrt(A) is necessary. Exact symbolic rational identity for this factor verified. χ is deliberately noncanonical, but the area change is accounted for in the next equation.

No canonical pointwise-axis-fixing analytic map can achieve H=(κ/2)u²v²: along y=0 it would have u(x,0)=x, v(x,0)=0, u_x=1, v_x=0 and det=1 hence v_y=1; the quadratic coefficient in y of the pulled-back H4 would be (κ/2)x² instead of (κ/2)x² B. This is already incompatible for x≠0. This does not forbid canonical normalization with reparametrized axes. We keep axis values unchanged and do not treat χ as the physical CHM conjugacy.

## 2. Exact resummed continuous cohomological equation

Write S(x,y) for an analytic symmetric even-even forcing divisible by x⁴y⁴. Seek generator P odd-odd and antisymmetric, divisible by x³y³. In original canonical coordinates use {H,P}=H_x P_y−H_y P_x. With tilde denoting composition with χ^−1 and j=Jχ∘χ^−1, chain rule gives
{H,P}∘χ^−1 = j κ uv D Ptilde,
D=v∂v−u∂u.
Define T=(S∘χ^−1)/j, which is analytic, even-even, symmetric, divisible by u⁴v⁴. The equation without code correction is κ uv D Ptilde=T. Let Π denote diagonal projection:
ΠQ(u,v)=(1/(2π))∫_0^(2π) Q(u exp(−it),v exp(it)) dt.
It retains precisely monomials u^a v^a. Necessary and sufficient compatibility is ΠT=0. If satisfied, the unique odd-odd antisymmetric analytic solution is
Ptilde=(1/κ) D^−1(T/(uv)).
D^−1 acts on u^a v^b, a≠b, by 1/(b−a), and zero on diagonal. Explicit bounded angular integral for any Q:
D^−1 Q=(i/(2π))∫_0^(2π)(t−π) Q(u exp(−it),v exp(it)) dt.
Indeed integral on e^(ikt), k=b−a≠0, is 1/k after prefactor i; k=0 gives zero. Symmetry of T makes Ptilde antisymmetric and parity and divisibility give the required axes condition. Pulling back P=Ptilde∘χ gives an axis-fixing Hamiltonian generator in the original canonical chart. This is exact analytic inversion of the differential operator, not an analytic embedding of the discrete map.

For arbitrary S the same formula with diagonal killed solves
{H,P}+R=S,
R=Jχ [(ΠT)∘χ].
This R is a *model resonant correction*, not the actual functional-code column of MAG-009. In fact ΠT is a power series in (uv)², starting with (uv)^4. Thus R=Jχ times an analytic function of H, with the relevant vanishing on axes. For the equation without any correction this formula identifies the precise obstruction, rather than assuming it vanishes.

## 3. Analytic norm estimate

Take a closed complex bidisk of radius r in (u,v) lying strictly inside the inverse-chart domain; all functions analytic on a neighborhood. Let ||.||_r denote the sup on that bidisk. The rotations in §2 preserve it, so ||ΠQ||_r<=||Q||_r and ||D^−1 Q||_r<=π/2 ||Q||_r (integral of |t−π|). Division by uv on a divisible function has norm <=r^−2 by the maximum modulus principle on the distinguished boundary. Therefore
||Ptilde||_r <= π/(2|κ|r²) ||T||_r = 9π/(4r²)||T||_r,
||ΠT||_r <= ||T||_r.
Equivalently on Ω_r=χ^−1(closed bidisk), ||P||_Ωr <= [9π/(4r²)] sup_Ωr |S/Jχ|. The radius and coordinate chart are fixed, with no factor growing with homogeneous degree. No iterative radius loss in this continuous linear problem; comparison with round bidisks in old coordinates involves fixed geometric radius distortion. The inverse in the analytic class may have large old-coordinate individual Taylor transfer coefficients, which is consistent with MAG-032. This does not provide a same-round-bidisk bound for an arbitrarily chosen old-coordinate input on the same radius. In particular do not infer that the previously proved two-block linear lower bound was false.

The model projection is diagonal in the new chart, not B_D H_C/B_C of MAG-009. To use actual code changes, denote by C_f δf the true infinitesimal target return-Hamiltonian response including the area chart. In this continuous model the necessary compatibility becomes Π[(S−C_f δf)∘χ^−1/j]=0. An analytic right inverse for that one-variable equation has not been constructed. Nor has the centered discrete coboundary been inverted: even if an actual analytic Hamiltonian embedding existed, sinh(L) rather than L introduces further complex resonances (cf. MAG-010). The present result removes the specific variable-coefficient differential loss only in the stated model.

## 4. Exact finite independent checks

Use G_n=x^(n/2−1)y^(n/2+1)−transpose, n=8,12,16,24,32, S={H4,G_n} as a test forcing in the continuous model. In SymPy QQ build χ and its inverse through degree 7, inverse density through degree 6, sufficient because S starts degree n+2 and final forcing cutoff N=n+8. Construct T by composition and multiplication, diagonal projection ΠT, divide each off-diagonal coefficient by κ(b−a) after dividing by uv, and pull back generator and resonant correction separately. Verify all coefficients of {H,P}+R−S through degree N are zero, P has leading G_n, and transformed P odd-odd antisymmetric with minimum exponents 3. All five tests PASS:
n | N | coefficient of (uv)^(n/2+2) in ΠT
8 |16|7/27
12|20|1/3
16|24|11/27
24|32|5/9
32|40|19/27
First transformed diagonal coefficient is analytically (n+6)/54: χ=(x(1+y²/24),y(1+x²/24))+O(5), inverse has opposite cubic terms, inverse density=1−(u²+v²)/24+O(4). Substitution in S=2κ(x^(n/2)y^(n/2+2)+transpose) gives central coefficient −κ(n/2+3)/6=(n+6)/54. Hence a resonant correction is genuinely needed even for this simple test. New inverse reorganizes the transfer into analytic composition; it does not set all resonant contributions to zero.

Executed /tmp/mag034.py, exact SymPy QQ, exit 0. [Script](../scripts/MAG-034-resummed-homological-model.py) retains the executed algorithm with comments clarified, readback verified, not independently rerun after upload. No new complete physical jets, no trajectory integrations, no exact discrete map inversion. D30 unchanged.

Next bounded direction: first analyze the continuous model with the actual leading boundary-column family B_D, via the transformed diagonal functional Π[(B_D∘χ^−1)/j], and determine whether the triangular scalar resonance equation has an analytic inverse (rather than only the unrestricted diagonal correction of §2). Then incorporate the actual higher code response from MAG-031 and discrete obstructions separately. Full analytic CHM OPEN.
