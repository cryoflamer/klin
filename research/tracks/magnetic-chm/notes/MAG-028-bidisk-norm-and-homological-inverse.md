# MAG-028. Норма на бідиску: компенсація гармонічного хвоста і рівномірне однорідне обернення

2026-12-06, #50, скінченний крок за запитом автора. PROVEN: точна границя sup-норми повного антисиметричного нормованого генератора MAG-027; незалежна від D оцінка повного некритичного однорідного обернення MAG-009 у sup-нормі бідиска (не тільки одиничної фізичної відповіді); Banach algebra з цією нормою на однорідних блоках; контрприклад до рівномірної оцінки градієнта. VERIFIED точні parity coefficient identities і чисельні FFT-діагностики до m=16384. OPEN контроль нелінійної рекурсії, похідних і збіжності. Вихідний HEAD 484442e294d5f486ff94925b1be3eed4475ef6ce. На початку в STATE вже був MAG-027, тому його не повторювали. #9/#10, checkpoint 263 незмінні; D30 не компенсовано. Зовнішню новизну не перевіряли.

## 1. Антисиметрична відповідь і sup-норма

У конвенціях MAG-027 m=4l>=8, D=m+4, C=D/2, i=C-2j, J=(C-4)/2, κ=-2/9. p_(m,j)=partial_(b_m)P_i/sigma_(m,0). Повний нормований гамільтоніан внутрішньої відповіді:
A_m(X,Y)=sum_(j=1..J) p_(m,j) [X^(C-2j-1)Y^(C+2j-1)-X^(C+2j-1)Y^(C-2j-1)].
Норма ||F||_* = max_(|X|<=1,|Y|<=1)|F(X,Y)|. За maximum modulus досить distinguished boundary. При X=e^(iφ),Y=e^(iψ), t=2(φ-ψ):
A_m=e^(i(C-1)(φ+ψ))*(-2i)*sum_j p_(m,j) sin(jt).
Отже ||A_m||_*=2||sum_j p_(m,j) sin(jt)||_L∞. Важлива антисиметрія: l1-норма незалежних коефіцієнтів з MAG-027 не є цією нормою, а повна l1-норма має ще factor 2.

MAG-027: рівномірно 1<=j<=J,
p_(m,j)=q_(m,j)[27/(8(2j+1))+O(1/m)], q_(m,j)=binom(D,C-2j)/binom(D,C).
З q<=exp(-4j²/D) маємо sum q=O(sqrt m). Тому заміна p на 27q/[8(2j+1)] дає O(m^-1/2) у sup-нормі. Розширення q до |j|<=C/2 додає лише два позитивні індекси з i=2,0, коефіцієнти яких O(poly(D)/binom(D,C)); помилка експоненційно мала.

## 2. Позитивне біноміальне ядро і точна границя

Розширене q визначає Fourier kernel
K_D(t)=sum_(j=-C/2..C/2) q_(m,j) e^(ijt)
=2^(D-1)/binom(D,C) [cos^D(t/4)+sin^D(t/4)].
Доказ: спочатку sum_(k=0..D) binom(D,k)e^(i(k-C)θ)=2^D cos^D(θ/2), потім усереднення θ і θ+π залишає тільки even k-C, і θ=t/2. D divisible by 4 гарантує C even і додатний знак. K_D>=0, (1/2π)integral K_D=1. Це позитивна згортка з нормою L∞->L∞ рівно 1.

Введемо F(t)=sum_(j>=1) sin(jt)/(2j+1), 2π-periodic odd. Для 0<t<π:
F(t)=sin(t) integral_0^1 x²/[1-2x² cos(t)+x^4] dx >=0.
Формулу можна довести Abel regularization або сумування геометричного ряду під інтегралом для fixed t not 0 mod 2π. Також
(π-t)/4-F(t)=sum_(j>=1) sin(jt)/[2j(2j+1)]
=sin(t) integral_0^1 x(1-x)/[1-2x²cos(t)+x^4] dx >=0.
Тут використано sawtooth sum sin(jt)/j=(π-t)/2, 0<t<2π (Abel logarithm). Ряд різниці absolutely summable, тому його границя при t->0+ нульова. F(t)->π/4 при t->0+. За odd symmetry ||F||_L∞=π/4.

Повна модельована відповідь sum q sin(jt)/(2j+1)=(K_D*F)(t), де convolution normalized by 2π. Верхня оцінка <=π/4. Для будь-якого fixed t in (0,π) вона прямує до F(t): q_(m,j)->1 при fixed j, q nonincreasing in j, тому Dirichlet tail bound O_t(1/K) uniformly in m для j>K, і перші K terms збігаються. Це також властивість approximate identity K_D. Звідси liminf sup >=F(t), а t->0+ дає π/4. Отже точна границя:
lim_(m->infinity) ||A_m||_*=2*(27/8)*(π/4)=27π/16.
Це усуває саме logarithmic loss MAG-027 в нормі повного антисиметричного полінома, не в l1 його коефіцієнтів. Усі скінченні m>=8 bounded (асимптотична оцінка + скінченні винятки). Не заявляємо рівномірну pointwise convergence до F, бо F має jump на 0.

## 3. Рівномірне обернення для довільного однорідного залишку

Більш загальний результат, не залежить від спеціального unit b_m response. Конвенції MAG-009: H_D∈W_D, симетричний even-even divisible by X^4Y^4, D even>=8, κ!=0 у вибраному масштабі, a=f_2!=0; B_i=8a(i-2)(D-2-i)binom(D,i)/[D(D-1)]. Внутрішній P degree D-2, basis X^(i-1)Y^(D-i-1)-transpose. C=D/2, I even 4..C. Позначити M=||H_D||_*.

Case D=4l+2, no center: choose eps=0, P_i=H_i/[κ(D-2i)]. On torus after factoring unit phases, h(θ)=2sum H_i cos((C-i)θ), p(θ)=-2i_complex sum P_i sin((C-i)θ), θ=φ-ψ. p'(θ)=-i_complex h(θ)/(2κ). p(0)=p(π)=0. By periodicity and parity enough θ∈[0,π]; integrate from nearer endpoint, distance<=π/2:
||P||_*<=π M/(4|κ|).

Case D=4l: choose required eps=H_C/B_C; |H_C|<=M, since coefficient extraction on torus. j=(C-i)/2, t=2θ. β_j=B_i/B_C in [0,1], nonincreasing in j (both binomial and quadratic factors decrease away from center). P_i=(H_i-β_j H_C)/(4κj). Split into primitive of noncentral H and boundary response. h(t)=H_C+2sum_j H_i cos(jt), p_H=-2i_complex sum H_i sin(jt)/(4κj). Derivative p_H'=-i_complex(h-H_C)/(4κ); p_H(0)=p_H(π)=0. Integrate to nearer endpoint as above: ||p_H||∞<=π M/(4|κ|). For p_B use uniform bound |sum_(j=1..J) β_j sin(jt)/j|<=1+π. Proof for unweighted partial sums: by periodicity and odd symmetry let t∈(0,π]; split at K=floor(1/t). Sum j<=K bounded by Kt<=1; for remaining j, |sum_(j=A..B) sin(jt)|<=1/sin(t/2)<=π/t. Abel summation against 1/j bounds remaining absolute sum by π/[t(K+1)]<=π. At t=0 it vanishes. Second Abel summation against monotone β_j≤1 preserves this bound. Therefore ||p_B||∞<= (1+π)M/(2|κ|), and
||P||_* <= (2+3π)/(4|κ|) ||H_D||_*.
The same loose constant works for both D cases; empty internal basis gives P=0. No optimal constant claimed. This applies to complex coefficients as well: primitive bound uses absolute values, boundary β is real independent of H. In the scaled physical case κ=-2/9. This is an operator estimate, uniform in D for fixed κ, not uniform in critical-field limit κ->0.

The boundary projection itself need not be bounded in sup norm. For D=4l, ||B_D/B_C||_*=1+2sum β_j, since nonnegative coefficients with maximum at X=Y=1. MAG-027 gaussian upper bound gives O(sqrt D); lower bound follows q>=1-4j²/C for j<=sqrt(C)/4, and quadratic factor bounded below away from zero there for sufficiently large D. Thus Θ(sqrt D). The combined projection-plus-homological-inversion is uniformly bounded because the primitive cancels this concentration. Estimating the projection and inverse separately in sup norm would miss it.

## 4. Analytic algebra and remaining derivative obstruction

For F=sum_(n>=0) F_n homogeneous, define ||F||_(A_r)=sum_n r^n ||F_n||_*. This is a Banach algebra: each homogeneous polynomial space finite dimensional and complete; l1 direct sum complete; ||(FG)_n||_* <= sum_(i+j=n)||F_i||_*||G_j||_*, by pointwise multiplication and triangle inequality. Such F represent holomorphic functions in open bidisk radius r and continuous functions on closed bidisk by uniform absolute convergence. Every function holomorphic on larger bidisk belongs to A_r by Cauchy extraction of total degree (common rotation and scaling).

Apply §3 blockwise, H_D -> P_(D-2), with code choices MAG-009. Then
||P||_(A_r) <= [(2+3π)/(4|κ|r²)] ||H||_(A_r).
Also |eps_(D-2)|<=M/(40|a|) by |H_C|<=M and MAG-009 |B_C|>=40|a|; hence the corresponding even code correction sum obeys <=||H||_(A_r)/(40|a|r²). Odd partner coefficients prescribed by reciprocal parity have multiplier <=4|a| and extra r factor. This is a same-radius linear analytic estimate in a multiplication algebra, unlike coefficient l2. Does not establish analytic convergence of actual nonlinear scheme.

Gradient loss remains and is sharp in general. D=4l>=12, choose H_D=X^(C-2)Y^(C+2)+transpose, ||H_D||_*=2, H_C=0 so eps forced 0. P has a single antisymmetric pair with coefficient 1/(4κ), total degree D-2. On torus one can choose relative phases so that the two derivative monomials add in modulus; triangle bound also gives equality. Thus ||∂_X P||_*=(D-2)/(4|κ|), and ratio to ||H_D||_*=(D-2)/(8|κ|). No uniform gradient inverse for arbitrary H in this norm. For individual homogeneous polynomial G_n the usual Cauchy inequality at radius 1+1/n gives ||∂_X G_n||_*<= e n ||G_n||_* (same Y); hence for r'<r, ||∂_X G||_(A_r')<=e/(r-r') ||G||_(A_r), using n(r'/r)^(n-1)<=1/(1-r'/r). This is a radius-loss estimate, not closure under iterated nonlinear corrections. Need exploit structure of actual nonlinear Poisson/determinant convolutions or a convergence scheme with controlled cumulative radius loss. Cannot infer convergence from bounded generator alone. In particular MAG-010 model discrete resonances and MAG-016 nonlinear derivative problem not solved by this estimate.

## 5. Checks and reproducibility

Actual local run /tmp/mag028.py, SymPy 1.14.0, NumPy 2.3.5, exact Fraction for rational factor h from MAG-027; q recursively in float, FFT on 2^18 equispaced t values over [0,2π). Underflow in far tail possible. Sampling lower plus Lipschitz error π/N_grid *2sum j|p_j| gives interval in exact arithmetic; numerical endpoints below exclude floating roundoff, not certified interval arithmetic. Model includes both edge frequencies. Checked exact parity binomial coefficient identity for D=8..64 step4; derivative-example arithmetic for D=12,16,32,64 PASS. Table:
m | sampled sup | sampled sup + Lipschitz bound | full model sampled sup | twice l1 difference
24 | 1.7302296279 | 1.7302573970 | 1.8590796701 | 0.2561361472
64 | 2.3767702370 | 2.3768281814 | 2.4741218384 | 0.1928392703
256 | 3.2096224809 | 3.2097681960 | 3.2736173554 | 0.1272992674
1024 | 3.8806477649 | 3.8809823867 | 3.9170747597 | 0.0772932565
4096 | 4.3743174637 | 4.3750436727 | 4.3931535138 | 0.0437917837
16384 | 4.7154949668 | 4.7170182662 | 4.7247140564 | 0.0236581425
Limit 5.301437602932776 independently proven. Checks of sampled norm vs model and error PASS. [Script](../scripts/MAG-028-bidisk-response.py) is the executed self-contained algorithm with explanatory docstring and unused import removed; repo readback verified. No new full nonlinear physical jets, no trajectory or direct F^4 test. D30 remains measured only. Next bounded step: derive a nonlinear homological estimate for actual Poisson/determinant forcing in A_r (including symmetry/near-diagonal derivative cancellation) or test radius-loss iteration; not simply invoke Banach algebra for derivatives. Full analytical CHM OPEN.
