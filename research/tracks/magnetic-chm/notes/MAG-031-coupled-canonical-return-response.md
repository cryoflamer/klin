# MAG-031. Спільна канонічна варіація фізичного й CHM-повернення

2026-12-06, #50, окремий скінченний крок. PROVEN формальна coupled return-log linearization, точна target-code differential та двоблокова схема обернення в заданій канонічній калібровці. VERIFIED спільні H4,H5,H6 фізичної та CHM-карт; exact leading boundary column, intermediate canonical lift та мінімакс симетричного even-even блоку для n=8,12,16,24,32; незалежна пряма finite code variation при n=8. OPEN асимптотика coupled response, одночасне спряження обох інволюцій, повна нелінійна мажоранта і збіжність. Вихідний HEAD 95932c52b6aab0068cfe3df95102e2c8d0ab4a07. #9/#10 і checkpoint 263 незмінні. D30 залишається лише виміряним фізичним залишком. Зовнішній пріоритет не перевірено.

## 1. Спільна канонічна карта

R=D_wall=rho=1, scaled coordinates MAG-030. For CHM in its native (X,Y), f(U)=f(X+Y)-f(X), F_f=(U,U-X-Y), invariant form f'(X)dX wedge dY. Canonical chart D_f(X,Y)=(X,f'(X)Y) fixes both axes pointwise since f'(0)=1. Use lowercase x,y in this chart to avoid confusion with native Y. Let h=1/f', S=x+h(x)y, U=f^(-1)(f(S)-f(x)), V=U-S. Exact canonical map
F=(U,f'(U)V).
From MAG-008/012 low h=1+x/3−x²/18+x³/54−x⁴/216+O(x^5), f=x−x²/6+x³/18−5x⁴/216+11x⁵/1080+O(x^6). Compute F through vector degree 5, then F^4 and its formal log as MAG-030. Exact QQ result F=(y,-x)+O(3) and
H4=−x²y²/9; H5=0; H6=−(x⁴y²+x²y⁴)/108.
These match independently obtained physical return in MAG-030's axis-normalized canonical chart. No claim of equality at higher orders in these two explicit charts. For the following finite response, only H4,H5,H6 and target low jet are needed. The common low coefficients do not imply cancellation of their brackets in a conjugacy equation: varying a relative coordinate change produces a commutator with the common Hamiltonian.

## 2. Exact code derivative including area-chart variation

At fixed canonical x,y vary f by df. Since native Y=h(x)y, dY=−y h(x)^2 df'(x), dS=dY. Differentiate implicit equation:
dU=h(U)[df(S)−df(x)−df(U)+f'(S)dY],
dV=dU−dY,
dF=(dU, df'(U)V+f''(U)V dU+f'(U)dV).
Thus the varying density chart is included. Differentiate 4-fold composition recursively: T0=id, dT0=0, T_(k+1)=F∘T_k, dT_(k+1)=dF∘T_k+DF(T_k)dT_k. For n divisible by 4 >=8, choose df=x^n−2n x^(n+1)/(3(n+1)), df_(n+2)=0. This is a choice of high even coefficient and its odd partner, with next even coefficient temporarily zero. Since h²=1+2x/3+0x²+0x³+O(x⁴), dh=−h² df' is odd through degree n+2; df_(n+3)=0. Higher terms may be chosen by exact odd dh and do not affect the requested degrees. dF starts at n, dT through n cancels (verified); compute through vector n+3 using only F through 5. Differential of formal log pullback on coordinates z:
d(log T*)z=dT−(dT∘T+DT(T)dT−2dT)/2 + O(degree n+4).
The omitted terms contain at least two additional order-2 increases from D_T, hence start at n+5 for dT of order n+1. Extract Hamiltonian B_{n+2}, B_{n+3}, B_{n+4} using H_d=(y a−x b)/d and assert derivatives. In particular B_{n+2} agrees coefficientwise with MAG-009 boundary column for a=f2=−1/6:
(B_{n+2})_i=−4(i−2)(n−i) binom(n+2,i)/[3(n+2)(n+1)], i even 4..n−2.
Independent verification at n=8: construct entire native f and f+df polynomial maps, using their own exact truncated area charts and implicit inversions to degree 11, compose each 4 times, subtract. This equals differentiated dT exactly. Nonlinear terms in df cannot occur through degree n+3 for n>=8. This test verifies actual CHM target variation, including chart, not a fit to MAG-027.

## 3. Coupled next-block test in a fixed canonical return-only lifting

Formal physical Hamiltonian transformed by precomposition exp(X_G) varies as {H_phys,G}. Therefore variation of physical-minus-target return log is {H_phys,G}−dH_f. This is exact at first order in perturbation parameters (using formal logs, not analytic flow embedding). Take chosen previous input H_(n+2)={H4,G_n}, G_n=x^(n/2−1)y^(n/2+1)−transpose, same as MAG-030. This is a synthetic input to the actual low-order physical/CHM linearized return operator, not measured high-order physical forcing.

At D'=n+2=2 mod4, for every df coefficient t the same previous response is obtained by adding t W_n to G_n, W_n=K_(n+2) B_(n+2), so {H4,W_n}=B_(n+2). This is the uniquely chosen noncentral homogeneous inverse in odd-odd antisymmetric class; no extra diagonal kernel because n/2 even and monomial exponents odd. Choose zero diagonal canonical kernel also in larger class. At degree n+3, solve {H4,W_(n+1)}=B_(n+3) by coefficient division κ(j−i); B_(n+3) has odd total degree, all exponents >=3, hence W_(n+1) axis-fixing canonical. H5=0 so this intermediate lift does not contribute at degree n+4. Choose no further homogeneous generator until measuring the next block. This defines a *return-only canonical lifting*, not the specific scalar lifting MAG-019, nor the full pair-of-involutions lifting.

At D=n+4 the next response before new compensation is
{H6,G_n}+t Z_D, Z_D={H6,W_n}−B_(n+4).
In the explicit Darboux chart Z_D need not itself lie in W_D. Its symmetric even-even projection Z_D^s lies in W_D: keep even-even exponents and average with transpose, all indices >=4 (checked). The other parity and antisymmetric components are not part of this measured block; they cannot cancel this projection in the diagonal principal bracket. The next even code df_(n+2) contributes its standard boundary column B_D, so its coefficient is forced by central compatibility. After this obligatory central compensation, the independent antisymmetric generator coefficients are those of
A=K_D{H6,G_n}, V=K_D Z_D^s.
The required correction has opposite sign if solving to cancel the response; norms unchanged. A agrees with physical a_n MAG-030 at i=C−2. V is not automatically the MAG-027 direction: different higher-degree gauge. Do not reuse scalar gauge response without accounting for changes of the measured degree n+2 generator.

## 4. Exact finite minimax of symmetric part

For n>=12, minimize M_n=min_t max_i |A_i+t V_i| over real t. Use interval intersection as MAG-025:
M_n=max(max_(V_i=0)|A_i|, max_(i<j,|V_i|+|V_j|>0)|A_i V_j−A_j V_i|/(|V_i|+|V_j|)).
Check chosen midpoint of feasible interval attains equality exactly. Here norm is independent coefficient max of the projected homogeneous generator, not sup of full polynomial nor full coordinate correction. This lower bounds the coefficient max of any full correction in this fixed return lifting (projection contractive), but other parity components may require larger corrections.

n | M_n exact | t exact | M_n/max|A_i|
12 | 26921/15401472 | −6763/7059008 | 0.00647610905957
16 | 196375/41443512 | −2595/44897138 | 0.0119313896111
24 | 393390371/37056911040 | −260563/1147065800484 | 0.0163750749376
32 | 140497093867/9588451738344 | −75866637/82608506914057870 | 0.0163103190140

M_n/n respectively 0.000145662484, 0.000296148587, 0.000442326816, 0.000457898137. V at nearest index respectively −306229/1080, −8009833/1152, −8353977361/2880, −1527031125329/1536. Ratios V_(C−4)/V_(C−2) respectively 0.0477910,0.0779332,0.1217953,0.1565452. Thus joint code variation can suppress the projected loss considerably (98.36–99.35% in tested blocks), but cannot annihilate all projected coefficients at those four n. Nonzero exact minima at finite n do not prove asymptotic linear growth or divergence. The physical-only n/32 bound MAG-030 is not an obstruction of the same magnitude for this coupled problem. The one-step conjugacy of both involutions may impose additional conditions on lifting, and no actual nonlinear high-degree forcing was computed. No inference of analytic solvability from the small finite ratios.

## 5. Verification and next direction

Executed /tmp/mag031.py, SymPy QQ, with args 8 12 16 24 32, exit 0. Earlier trial with 48,64 exceeded 20s total limit after completing 32; no numbers claimed for those. Initial unsymmetrized even-even profile was not symmetric; corrected by explicit average with transpose, all final data recomputed. Checks: canonical CHM low log; exact boundary and Hamiltonian derivatives at all five n; all intermediate lift equalities, projection admissibility; four exact minimax assertions; independent finite variation n8. [Script](../scripts/MAG-031-coupled-return-response.py) retains executed algorithm, comments shortened; repository readback verified, not rerun after upload. No new full scalar physical Q jets, trajectories or full one-step conjugacy. D30 unchanged. Next bounded direction: derive fixed-offset asymptotics of V for this canonical lifting by local coefficient stencil (rather than extending expensive direct compositions), compare to A and determine whether minimum M_n/n tends to zero or positive limit; account for actual one-step lift before applying to physical recursion. Full CHM OPEN.
