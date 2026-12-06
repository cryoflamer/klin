# MAG-033. Однокрокове підняття пари інволюцій і незмінність симетричної відповіді

2026-12-06, #50, окремий скінченний крок. PROVEN: точне лінеаризоване обернення однокрокового рівняння в канонічній карті з фіксованою другою інволюцією; класифікація проміжних свобод; незмінність симетричної even-even проєкції MAG-031 при примусовому піднятті обох інволюцій, за фіксованих нижчих даних і однієї варіації коду. VERIFIED 5 exact QQ pair lifts та 5 незалежних порівнянь return projection при n=8,12,16,24,32. OPEN повна нелінійна рекурсія, багатоблокові зміни коду, збіжність. Вихідний HEAD b22fce405cafa27f9d3369ebaf5213f12d815c08. #9/#10, checkpoint 263 незмінні, D30 не компенсовано. Зовнішній пріоритет не перевірено.

## 1. Канонічна карта і рівняння однокрокового підняття

R=D_wall=rho=1, scaled coordinates, κ=-2/9. У фізичній карті MAG-030 (X=A(u),Y=B(u)x) друга інволюція є точним відбиттям, так само як у канонічній CHM-карті D_f(X,Y)=(X,f'(X)Y) MAG-031. Пишемо x,y для канонічних координат, B=(x,-y), J=(y,-x), F=B A; A=B F. Отже спряження F разом зі збереженням B еквівалентне спряженню обох інволюцій. Застосовуємо відомий формальний низькопорядковий match як базу; не припускаємо аналітичної збіжності. F=J+O(3), H4=−x²y²/9,H5=0,H6=−(x⁴y²+x²y⁴)/108, як у MAG-030–031.

Нехай P — нескінченно малий канонічний генератор, X_P=(P_y,−P_x), {H,P}=H_x P_y−H_y P_x. Для precomposition conjugacy C^−1 F C, C=exp(εX_P), derivative χ_F(P)=DF X_P−X_P∘F. Умова незмінності B еквівалентна X_P(Bz)=DB X_P(z). Оскільки B антисимплектична, це еквівалентно P∘B=−P (без сталої для axis-normalized generators). Отже P непарний за y. Фіксація осей поточково вимагає grad P=0 на обох осях, тобто P divisible by x²y².

Якщо перший невідповідний векторний степінь l, а R_l — залишок target minus transformed source, K_(l+1) визначається X_K=J^−1 R_l. При P_(l+1) новому однорідному генераторі J^−1 χ_J(P)=X_(P−P∘J). Тому рівняння підняття P−P∘J=K. Коли d=l+1 непарний, J*²=−1 на однорідних поліномах степеня d, тому єдиний розв'язок P=(K+K∘J)/2. Коли d парний і P odd in y, P також odd in x, P∘J=−P^T. Рівняння P+P^T=K визначає симетричну частину P^s=K/2, антисиметрична P^a вільна. Ця класифікація точна для кожного нового homogeneous layer; для existence of lift use finite-group cocycle lemma Research 250 §2 with noncritical return id+O(3), MAG-009. Немає додаткового diagonal kernel у степені n=4l: (xy)^(n/2) even in y і заборонений B.

## 2. Явне підняття одиничної варіації коду

n=4l>=8, df=x^n−2n x^(n+1)/(3(n+1)), next even coefficient temporarily zero, as MAG-031. Всі lower data fixed. This is the infinitesimal code direction, not a new physical forcing. Exact differential dF from MAG-031 includes the varying density chart. Leading variation:
L=(x+y)^n−x^n−y^n,
dF_n=(L−n x^(n−1)y,L−n xy^(n−1)).
Let W_n be the unique odd-odd antisymmetric generator with {H4,W_n}=B_(n+2) (leading code column MAG-009). Explicit coefficient of x^(i−1)y^(n+1−i) is B_i/[κ(n+2−2i)], i even 4..n−2. It commutes with B and J to leading order, so χ_F(W_n) starts at vector degree n+1 (F2=0). The code response of the return is compensated through Hamiltonian degree n+2 by W_n.

At vector degree n the forced generator P_(n+1) is obtained from K with X_K=J^−1 dF_n:
K=−[(x+y)^(n+1)−x^(n+1)−y^(n+1)]/(n+1)+x^n y+xy^n.
It is symmetric, and P_(n+1)=(K+K∘J)/2 simply retains even-x/odd-y part. Equivalently
P_(n+1)=−1/(n+1) sum_(i even,2<=i<=n−2) binom(n+1,i)x^i y^(n+1−i).
This fixes both axes and commutes with B. It is unique, not a new tuning parameter.

At vector degree n+1 define R_(n+1)=[dF−χ_F(W_n+P_(n+1))]_(n+1), X_K2=J^−1 R_(n+1). The return agreement through vector degree n+1 and the lifting lemma guarantee solvability of this next layer. Hence K2 is odd-odd symmetric with grad zero on axes, and take Q_(n+2)=K2/2 symmetric, choosing the new antisymmetric freedom zero until the next return residual is measured. It can have a substantial diagonal coefficient, so ignoring it is not legitimate for full pair matching. For n=8,12,16,24,32 exact [x^(n/2+1)y^(n/2+1)]Q respectively −21/5, −550/7, −35035/27, −12584726/39, −1325912625/17.

At vector degree n+2 the return difference vanishes automatically (even vector degree, after matching both maps through n+1; proof as Research 250 §2, with return id+O(3)). The lifting lemma therefore gives another unique odd-degree generator P_(n+3) via the same (1+J*)/2 formula. All four layers commute with B. Thus code-only variation matches both designated involutions through vector degree n+2 exactly at first order in variation parameter, for all n divisible by 4 >=8 under the stated formal matching assumptions.

## 3. Effect on the next projected return

Let D=n+4. The logarithm return variation for the matched pair, source minus target, has Hamiltonian in degree D
Z_pair={H6,W_n}+{H5,P_(n+1)}+{H4,Q_(n+2)}−B_(n+4)
=Z+{H4,Q_(n+2)},
Z={H6,W_n}−B_(n+4) from MAG-031. P_(n+3) contributes only at degree n+5 or above; H5=0. The full variation is linear, no products of perturbation generators at this order in parameter. Q odd-odd symmetric implies {H4,Q} even-even antisymmetric, since swap is anti-symplectic and H4 symmetric. Its symmetric projection is zero. On the other hand Z_pair itself lies in W_D because both involutions match through n+2, return axis values and monodromy are equal (exact even reciprocal derivative choice through relevant degree), and leading error reversibility gives the symmetries (Research 250 §3, MAG-009). Consequently
Z_pair = Sym_even-even Z
exactly, not only at leading large n. Forced Q removes the unwanted parity/antisymmetry in the return calculation; it cannot change the symmetric even-even forcing. In this computation Z already has even-even parity after pair lifts, and the identity is verified coefficientwise below.

The antisymmetric part of Q_(n+2) was left zero by choice. Allowing it gives exactly the new internal unknown P_(D−2) used by K_D, not an additional control parameter. Its effect {H4,P_(D−2)} is the usual diagonal homological operator. The new code df_(n+2) has one forced central coefficient as in MAG-009. Therefore the previous MAG-031 projected coupled direction V=K_D Sym_even-even Z is the genuine next-block code direction after completing the pair lift in this calibration, with fixed lower jets. The test generator G_n of MAG-030–032 already commutes with the linear pair; any forced odd-degree intermediate lift has no effect via H5, and any forced symmetric part in degree n+2 has zero projection via H4. This identifies the same two-block linear transfer contribution A+tV for that test input. It does not say that an actual nonlinear physical sequence has precisely this forcing: other inhomogeneous lower-order terms can add to the block. Nor does it exclude a change of older code parameters or axis normalization. The result of MAG-032 (liminf M_n/n>=1/672, Θ(n)) remains applicable to that specific projected test-transfer and one-code optimization after completing the intermediate pair lift. No general lower bound for the entire physical conjugacy, and no divergence result.

## 4. Exact checks

Executed /tmp/mag033.py using low-jet definitions of /tmp/mag031.py, SymPy QQ. For each n=8,12,16,24,32:
- W_n bracket equality, parity and antisymmetry;
- explicit K and unique P_(n+1), exact χ_F lift through vector degree n;
- derive K2 from actual residual, verify parity, symmetry, axis divisibility, choose Q=K2/2, match degree n+1;
- unique P_(n+3) from next residual, axis divisibility and parity; match through n+2;
- compute leading residual at n+3 and its four rotated contributions directly, recover Hamiltonian Z_pair, verify membership in W_D;
- independently differentiate full target fourfold composition and its formal log as MAG-031, verify {H4,P_(n+1)}=B_(n+3), and exact Z_pair=Z+{H4,Q}=Sym_even-even Z.
All 5 pair lifts and 5 coefficientwise return comparisons PASS, local exit 0. Numbers of monomials in W,P,Q,P3 were respectively (2,3,3,4), (4,5,5,6), (6,7,7,8), (10,11,11,12), (14,15,15,16). No new full physical scalar Q jets or trajectories, nor finite nonlinear conjugacy of the whole physical pair. The [script](../scripts/MAG-033-pair-lifting.py) retains the executed calculation with path changed to relative repository MAG-031; readback verified; repository wrapper not separately run.

## 5. Next bounded direction

The particular intermediate pair freedom cannot remove the MAG-032 loss. Do not continue to search for an extra parameter in the same degree. Explore a genuinely different organization of the problem: (a) sum the shared H4+H6 part of the homological operator before inversion, as a variable-coefficient first-order differential operator (continuous log model only, discrete correction remains), or (b) use the exact scalar angular layer equation MAG-015–016 and analyze its coupled nonlinear forcing in a Gevrey majorant. Linear growth of a two-block transfer is not in itself proof of divergence. Full analytic CHM OPEN.
