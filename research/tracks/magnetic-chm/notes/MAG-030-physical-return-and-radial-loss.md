# MAG-030. Фізичний логарифм повернення та лінійна втрата в наступному блоці

2026-12-06, #50, окремий скінченний крок. PROVEN формальна identity centered discrete response через degree n+4; інваріантність H6 під axis-pointwise canonical gauge tangent to identity; точна лінійна асимптотика одного коефіцієнта homological inverse фізичного H6-response за фіксованим MAG-009. VERIFIED фізичний QQ return logarithm через H8 та шість незалежних прямих centered composition tests. OPEN спільна фізично-CHM варіація коду та координат, повна нелінійна мажоранта і збіжність. Вихідний HEAD 89a33d43fb006ba51142c89ad409b5ff4b02f3c2. #9/#10, checkpoint 263 незмінні. D30 не компенсовано. Зовнішню новизну не перевіряли.

## 1. Точна канонічна карта з фізичною параметризацією осей

R=D_wall=rho=1, scaled angle x=sqrt(3)theta, B(u)=sqrt(1-2u/3-u²/3), C(x)=cos(x/sqrt(3)), S(x)=sqrt(3)sin(x/sqrt(3)). У конвенціях MAG-012,016
v=V(u,x)=(1-u)(C(x)-1)+B(u)S(x).
Xi(u,v) — analytic inverse of V(u,.) on branch through origin. Фізична Darboux form du wedge dx. Physical map in this chart F(u,x)=(V(u,x),-Xi(V(u,x),u)); this is I_B I_A in radial chart with I_B reflection of angle. Exact local branch, no trajectories.

For both axes to carry the same scaled physical angle, set
A(u)=integral_0^u dt/B(t)=T^{-1}(u), T(x)=V(0,x),
X=A(u), Y=B(u)x.
Indeed T'(x)=B(T(x)) on the local branch; det of chart = A'(u)B(u)=1. X-axis x=0 parametrized by physical angle A(u); Y-axis u=0 parametrized by x. This chart is not claimed to be the full CHM chart. It fixes the prescribed physical parametrization and canonical area exactly. Expansion A=u+u²/6+u³/9+..., B=1-u/3-2u²/9+....

In the initial u,x chart the quadratic part of F is (-ux/3-x²/6,-u²/6-ux/3). In the new X,Y chart F=(Y,-X)+O(3). Exact truncated substitutions in QQ show det DF=1 through degree 6 in initial chart, inverse chart composition id through degree 7 and zero quadratic coefficient in new chart.

## 2. Formal return logarithm

T_ret=F^4 in this new chart, T_ret=id+O(3). Distinguish T_ret from the axis function T(x) above. Let D_T act on functions by D_T G=G∘T_ret−G. It raises total degree at least by 2. log(T_ret^*)=sum_(k>=1)(-1)^(k+1)D_T^k/k, formally. Because T_ret is canonical, this log is a formal Hamiltonian derivation X_H acting on functions as {G,H}, with bracket {F,G}=F_X G_Y−F_Y G_X, X_H=(H_Y,−H_X). The calculation uses finite jets and does not assume convergent logarithm. For each homogeneous vector (a,b) of degree d−1, H_d=(Ya−Xb)/d, verified by both derivatives. With coordinate jets through 7, terms k<=3 suffice.

Exact output:
H4=−X²Y²/9 (κ=-2/9);
H5=0;
H6=−(X⁴Y²+X²Y⁴)/108;
H7=−X³Y⁴/486;
H8=−7(X⁶Y²+X²Y⁶)/9720+61X⁴Y⁴/34992.
H7,H8 stated only for this explicit chart. Only H4,H5,H6 used below. Leading H4 agrees with MAG-009 in scaled coordinates. H6 has nonzero angular dependence.

Invariance claim with precise scope: consider two analytic or formal canonical charts with identity linear transition, both parametrizing both axes pointwise in exactly the same way. Transition fixes both axes pointwise. If its first nontrivial homogeneous vector degree k is canonical, its generator P_(k+1) has gradient vanishing on both axes, hence is divisible by X²Y². In degree k=2 no such generator exists; degree k=3 has only P4=c X²Y². Conjugation changes H6 only by the degree-6 bracket with P4, which vanishes since H4 proportional X²Y². H4,H5,H6 therefore identical in all such charts. This does not cover transformations that alter axis parametrization, or noncanonical variable changes. An auxiliary calculation in chart exp(X_(u²x/6)) alone gave asymmetric H6 (X⁴Y²/36−X²Y⁴/108); that chart does not fix the exact physical axis parameter to cubic order, so is not a counterexample. It was not used for final response.

## 3. Exact centered response of the physical return

For n=4l>=8, choose G_n=X^(n/2−1)Y^(n/2+1)−transpose. This is admissible odd-odd antisymmetric internal generator. Define centered scalar coboundary C_T G=(G∘T_ret^-1−G∘T_ret)/2. With L_H G={G,H}, C_T=−sinh(L_H), formally. L_H starts raising degree by 2, H5=0. The cube of L_H raises degree at least 6, so exactly through degree n+4:
C_T G_n={H4,G_n}+{H6,G_n}+O(degree n+5).
Equivalently raw discrete response has a second-iterate H4 term at degree n+4 which cancels in centered difference. This identity follows from formal composition; no analytic embedding of T_ret in a flow assumed.

Direct independent evaluation: truncate actual physical T_ret and its inverse through degree 5 (sufficient for high G_n through n+4), evaluate powers of coordinates with exact QQ and truncation at n+4. For n=8,12,16,24,32,64 all coefficients of centered difference equal the two brackets exactly. This verifies the physical discrete operator, not only a single bracket model.

## 4. Remaining radial factor after obligatory central compensation

Let λ=−1/108, H6=λ(X⁴Y²+X²Y⁴). D=n+4, C=D/2, E_2=X^(C−2)Y^(C+2)+transpose, E_0=X^C Y^C. Direct monomial bracket:
{H6,G_n}=λ[(6−n) E_2+2(n+6) E_0].
Both powers are in W_D. In the MAG-009 combined inverse K_D the central correction is forced, so subtract central coefficient times B_D/B_C. The coefficient at independent basis index i=C−2 of resulting generator is
a_n= λ[(6−n)−2(n+6)β_n]/(4κ)
= [6−n−2(n+6)β_n]/96,
β_n=B_(C−2)/B_C=(C−4)C/(C−2)^2 * C(C−1)/[(C+1)(C+2)].
Here κ=-2/9, and β_n→1. Therefore
a_n/n→−1/32.
Since coefficient extraction is bounded by the sup norm on the unit bidisk, ||K_D{H6,G_n}||_*>=|a_n|. The leading input H_(n+2)={H4,G_n}=2κ(X^(n/2)Y^(n/2+2)+transpose) has norm 4|κ|=8/9. Thus liminf (||K_D{H6,G_n}||_*/(n ||H_(n+2)||_*)) >=9/256. This is a physical H6 in a fixed-axis canonical chart, not an arbitrary F_s model of MAG-029. The input G_n is a chosen test, not a measured actual high-order coordinate coefficient. Central code compensation at D is included; the freely adjustable code at other blocks and simultaneous variation of the target CHM map are NOT included. This does not prove a lower bound for the full coupled physical residual or for all gauges, nor factorial growth. It rules out eliminating the radial factor solely by centered symmetrization of this physical response and the fixed principal inverse. In particular H6 is common to any target canonical return matching the same axes to that order; a common operator contribution could cancel in a fully coupled variation, which requires explicit analysis.

Exact a_n:
n=8 −53/384;
12 −583/2160;
16 −305/768;
24 −4481/6912;
32 −13799/15360;
64 −7773/4096.
a_n/n respectively ≈−0.01725260, −0.02249228, −0.02482096, −0.02701220, −0.02807414, −0.02965164. Asymptotic limit −0.03125.

## 5. Reproducibility and next step

Executed /tmp/mag030.py (auxiliary quadratic normalization), /tmp/mag030-axis.py (final exact physical chart, log and six centered comparisons). Initial attempt QQ constructor with SymPy Integer factorial failed, corrected to int; final run exit 0. [Script](../scripts/MAG-030-physical-return-response.py) is the executed final algorithm with unused helper functions removed and explanatory docstring. Repo readback verified. No full high-order physical Q jets, no trajectory computations; high n response uses only T_ret through degree 5. D30 remains measured only as MAG-025.

Next bounded direction: derive the actual coupled discrete linearization of physical-vs-CHM conjugacy with variation in f and the area chart, compare its next-block symbol with the physical-only a_n above. Determine whether common H6 and target-code response can cancel the radial coefficient or whether it survives on a subspace of genuine residuals. Do not treat one tested input G_n as actual nonlinear forcing. Full CHM analytical convergence OPEN.
