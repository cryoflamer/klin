# MAG-027. Рівномірна відповідь профілю і точний логарифмічний закон

2026-12-06, #50, скінченний крок за запитом автора. PROVEN у фіксованій формальній схемі MAG-019/022: exact two-index rational response, рівномірний розклад нормованої чутливості внутрішнього генератора, l1=(27/32)log m+O(1), l2 і max границі. VERIFIED symbolic QQ(m,j), exact edge checks, 105 noncentral slopes MAG-021. NUMERICAL оцінка норм через формулу до m=16384. OPEN нелінійна мажоранта і аналітичність CHM. #9/#10, checkpoint 263 незмінні; D30 не компенсовано. Зовнішній пріоритет не перевірявся.

## 1. Точна формула

Конвенції MAG-026: m=4l>=8, D=m+4, C=D/2, c=m/2, N=binom(D,C), j=1..(m-4)/4, i=C-2j, κ=-2/9. β_i=(1-16j²/m²)q_(m,j), q_(m,j)=binom(D,i)/N. V_j=partial_(b_m)R_i/N у допоміжній gauge db_(m+2)=0. Новий спосіб exact symbolic stencil: замість N нормувати всі coefficient computations на binom(D,i). Для binomial ratio з відступом a,b, віддзеркалити b->a-b, якщо b має +2j; тоді b=integer-2j. Всі factorial shifts відносно i=C-2j тепер сталі, отже всі ratios rational in QQ(m,j). При d=b-(2-2j), e=a-4-d ratio=facratio(D,a-4)/(facratio(i,d)facratio(D-i,e)), facratio(x,n)=(x+n)!/x!. Далі exact recurrence MAG-022, з branch a=1: b=1-2j -> zero, b=1+2j -> divide by c+b. Нормований локальний E-коефіцієнт множимо на -4(C-2)^2/[i(D-i)(i-2)(D-i-2)] і дістаємо V_j. Це точна раціональна функція двох індексів:
V_j=m² T(m,j)/[5184(4j²-1)(16j²-m²)(m+1)(m+2)(m+3)(m+4)].
T=
253952j^8+73728j^7m-86016j^7-59904j^6m²+30720j^6m-264192j^6
-12288j^5m³+23808j^5m²-313344j^5m-27648j^5
+3744j^4m^4+768j^4m³-70656j^4m²+145920j^4m+61440j^4
+480j³m^5-2352j³m^4+21312j³m³+81792j³m²-74496j³m+110592j³
-62j²m^6-168j²m^5+5032j²m^4+8640j²m³-7616j²m²+28800j²m-48896j²
+75jm^6+84jm^5-1356jm^4-3792jm³-7296jm²+768jm+3072j
-22m^6-102m^5-628m^4-1800m³-592m²+768m-2304.
No interpolation. Для j=0 використовуємо V_0=V_1+sigma_(m,0)/N, exact MAG-022.

Edge validity: у stencil всі індекси admissible для m>=4j+8. При m=4j+4 (i=4) два formally extra coefficients у layer a=-1 з b=-2j-1 і b=2j+1 точно нульові; у a=0,b=2j+2 формула дає саме prescribed axial coefficient 1/binom(D,4) в новій нормалізації. Перевірено символічно. Інші basis indices залишаються admissible. Explicit axis terms m,m+1,m+3 у nonlocal residual вже враховано; local pure-axis m coefficient при edge охоплений a=0, решта axial terms не досягає target exponents у потрібних residual/fit degrees. Тому формула поширюється на всі j=1..(m-4)/4, включно з edge. Порівняно всі 105 нецентральних різниць (m=8..64 step4, j>=1) з фактичними QQ slopes MAG-021, exact PASS. Central difference береться з окремо доведеної MAG-022. Символічні edge assertions і повний список stencil indices в скрипті.

## 2. Рівномірний розклад

W_j=(1-16j²/m²)V_j/m². Сингулярний-looking edge factor exactly cancels:
W_j=-T(m,j)/[5184(4j²-1)m²(m+1)(m+2)(m+3)(m+4)].
Верхній m-degree у T дорівнює 6, його coefficient -62j²+75j-22=-(2j-1)(31j-22). Інші мономи m^a j^b мають a<=5, a+b<=8. Рівномірно при 1<=j<=m/4, j^b/(4j²-1)=O(j^max(0,b-2)). Тоді кожний такий моном після ділення на denominator O((j/m)^(6-a))=O(j/m), оскільки b-2<=6-a. При b<2 та сама оцінка, використовуючи j>=1. Leading denominator m^6(1+O(1/m)). Отже
W_j=(31j-22)/[5184(2j+1)]+O(j/m)
з абсолютною сталою для всього діапазону j.
S_m=sigma_(m,0)/(m²N)=-25/5184+O(1/m);
V_0/m²=W_1/(1-16/m²)+S_m=-22/5184+O(1/m).
Нормована відповідь p_(m,j)=partial_(b_m)P_i/sigma_(m,0)
=q_(m,j) [W_j-(1-16j²/m²)V_0/m²]/(4κj S_m).
Difference of leading terms=(31j-22)/(5184(2j+1))+22/5184=75j/[5184(2j+1)]. Error O(j/m)+O(j²/m²)=O(j/m). Після division by j:
p_(m,j)=q_(m,j)[27/(8(2j+1))+O(1/m)]
uniform all j. Уточнення MAG-026, не лише pointwise. Норми над independent half-profile; повний antisymmetric polynomial l1 має factor 2.

## 3. Гаусова межа і точний коефіцієнт логарифма

q=prod_(l=0..2j-1)(C-l)/(C+l+1). log(1-x)<=-x, x=(2l+1)/(C+l+1); C+l+1<=D. Sum(2l+1)=4j², тому q<=exp(-4j²/D). Також 0<=1-q<=sum x<=4j²/C (union/product inequality). Отже sum q=O(sqrt m). При J=floor sqrt m, для sufficiently large m J<=max j:
sum_(j<=J)(1-q)/(2j+1)=O(J²/m)=O(1);
sum_(j>J)q/(2j+1)=O(1), integral comparison with exp(-4j²/D)/j. Тому sum q/(2j+1)=sum_(j<=J)1/(2j+1)+O(1)=(1/4)log m+O(1). Uniform error contribution to sum |p| is O(sum q/m)=O(m^-1/2), by reverse triangle inequality. Це дає
||p_m||_1=(27/32)log m+O(1).
Не просто upper bound, coefficient proved. Також extension by zero of finite p_m converges in every l^s, s>1, and l^infinity to 27/[8(2j+1)], since q<=1 and 1/m<=1/(4j), domination O(1/j), pointwise convergence and summability for s>1; l^infty follows from uniform tail O(1/j). Consequently
lim ||p||_2=(27/8)sqrt(pi²/8-1)=1.6315622356792916,
lim ||p||_∞=9/8.
Не встановлено замкненої nonlinear convolution bound у l2: l2 не є convolution algebra без додаткових ваг. Не плутати response P with full Q or derivative grad P; differentiation adds degree factors. Log loss alone does not imply convergence; repeated losses could accumulate. Для radius r'<r одноразовий log factor absorptive at cost O(1+log(1/(1-r'/r))); це не ітеративний convergence theorem.

## 4. Контрольні обчислення

Local exact QQ(m,j) derivation /tmp/mag027.py, /tmp/mag027-check.py, /tmp/mag027-edge.py. Edge coefficient check initially used 1 instead of 1/binom(D,4); corrected normalization and simplified symbolic substitutions, all three edge assertions PASS. Polynomial support and denominator check /tmp/mag027-norm.py; initial structural equality of factored expressions failed, replaced by exact expanded difference. Exact 105 noncentral slopes PASS. Numerical norm diagnostics: rational bracket h evaluated with Fraction, q propagated in float (underflow in exponentially negligible far tail possible), norms summed float. No new full physical jets. Results (m,l1,l2,max):
24,0.9869013459,0.8418950954,0.8294270833
64,1.5766917938,1.0797034922,0.9978724888
256,2.5545075897,1.3166932828,1.0907728419
1024,3.6314777180,1.4606669500,1.1162705035
4096,4.7568218082,1.5417134701,1.1228064814
16384,5.9051614027,1.5852518365,1.1244509182.
l1-(27/32)log m at these m: -1.69458,-1.93237,-2.12424,-2.21695,-2.26129,-2.28264. These are not a proof of a constant term. Max of m*|h-27/[8(2j+1)]| on tested ranges from 7.8378 to 9.4578; no universal sharp constant claimed. [Reproduction](../scripts/MAG-027-uniform-offset-response.py) uses MAG-022 kernels and optional exact slopes log. Local equivalent computations executed, repository wrapper not independently rerun. No F^4 composition or trajectory tests.

Next: find a weighted analytic convolution algebra compatible with physical two-index response, or derive actual nonlinear forcing profile regularity, not just unit b_m response. In particular distinguish Sobolev l2 with tangential weights (s>1/2 for algebra) from coefficient max/minimax and l1; for the present response harmonic tail gives uniformly bounded weighted l2 only for tangential weights (1+j)^s, s<1/2, so naive Sobolev algebra strategy is borderline. Need separate nonlinear structure to overcome it. Full CHM OPEN.
