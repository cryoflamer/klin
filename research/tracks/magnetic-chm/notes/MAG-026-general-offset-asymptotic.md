# MAG-026. Загальна асимптотика відступів і гармонічний хвіст внутрішніх поправок

2026-12-06, #50, окремий крок за запитом автора. PROVEN (за формальною схемою MAG-019, stencil MAG-022 і граничним стовпцем MAG-009): асимптотика чутливостей для кожного фіксованого j>=0; гармонічна асимптотика чутливості внутрішніх поправок після центральної компенсації; необмеженість нормованої l1-норми цієї відповіді. VERIFIED символічний розрахунок у QQ(j), незалежні повні stencil limits j=0,1,2,5,6, повторна обробка точних повнопрофільних даних MAG-021. OPEN рівномірна асимптотика за зростаючим j, оцінки повного нелінійного Q та збіжність. Вихідний HEAD 8e43cdabb90f4f84d40781e6f7d01ad27a56d58f. #9,#10, checkpoint 263 незмінні. Зовнішній пріоритет не перевірявся.

## 1. Позначення і сфера доведення

R=D_wall=rho=1, scaled κ=-2/9, fixed lifting MAG-019. m=4l>=8, D=m+4, c=m/2, C=D/2, N_m=binom(D,C). j>=0 — відступ від центра, фіксований при m->infinity. i=C-2j. β_i=B_i/B_C, R_i=H_i/β_i; sigma_(m,j)=partial_(b_m)(R_(C-2j)-R_(C-2j-2)). Для обчислення використовуємо допоміжну gauge MAG-022 з db_m=1, db_(m+2)=0 і відповідною осьовою odd-корекцією db_(m+3). Самі нормовані R_i можуть відрізнятися від інших lifting на спільне зміщення; різниці та P_i нижче не залежать від цієї допоміжної зміни. Позначимо V_j(m)=partial_(b_m) R_(C-2j)/N_m у допоміжній gauge. Працюємо з локальним stencil MAG-022, який є точним для достатньо великого m за кожного фіксованого j (умови внутрішніх індексів MAG-025). Не переносимо точковий розклад на j~m.

## 2. Символічне доведення через три провідні Laurent coefficients

Використати q до degree 5, w/v до degree 4, L, Z=coef, Lz та z3,z4 з MAG-022 без зміни. Для generalized binomial ratio br(a,b)=binom(m+a,c+b)/N_m при фіксованих integer shifts a,b:
br(a,b)=2^(a-4)[1+l1/m+(l2+l1²/2)/m²+O_(a,b)(m^-3)],
A(s)=s(s+1)/2,
B(s)=-s(s+1)(2s+1)/12,
l1=A(a)-A(4)-2[A(b)+A(a-b)-2A(2)],
l2=B(a)-B(4)-4[B(b)+B(a-b)-2B(2)].
Доказ: log Γ(M+s+1)/Γ(M+1)=s log M+A(s)/M+B(s)/M²+O_s(M^-3) для цілого fixed s — безпосередньо з finite factorial products, розкласти log(1+k/M), для negative shifts взяти reciprocal. Підставити M=m,c=m/2, відняти відповідний log ratio для (a,b)=(4,2). Коефіцієнти є поліномами за shifts, тому можна залишити b affine symbolic in j.

У notation MAG-022 p(a,b) — coefficient normalized by N_m of u^(c+b) w^(m+a-c-b), a=-1,0,1,2. Для fixed offsets p(-1,b)=O(m), із leading formula MAG-022, усі b odd у цій формулі ненульові. Локальні kernel coefficients K_h(I,J,l), h=0..4, є поліномами за I,J степеня <=h+1 (бо [degree d](w/v)^J polynomial degree <=d, derivative додає максимум один). Тому послідовна рекурсія MAG-022, із діленням на i або 2i, дає p(a,b)=O(m^(a+2)). Axis contribution на residual degree m+a-1 не перевищує m^(a+3). Достатньо зберігати тільки три верхні можливі степені:
p(a,b): m^(a+2),m^(a+1),m^a;
residual res(a,...): m^(a+3),m^(a+2),m^(a+1).
Відкинуті члени не можуть повернутися в ці три коефіцієнти, бо multiplication with K_h raises order by at most h+1, і division by i lowers order by 1. Reciprocal of a polynomial uses exactly three leading Laurent coefficients. Axis terms use br expansion above, including z3,z4 corrections as MAG-022; їхній степінь також не вимагає нижчих членів. Thus no asymptotic interpolation.

Взяти target coefficient exponent c+1-2j, j symbolic integer>=1. В a=1 (paired kernel lifting) є branch, визначена zero lower-index coefficients і center factor 2. Обчислення stencil у QQ(j) відстежує всі branch arguments для цього target: лише 1-2j,1+2j. При j>=1 перший <1, другий >1, тобто однакове правило для всіх j>=1, центральний exception не використовується. При j=0 центральний випадок окремо перевірений exact full stencil. У a=-1,0,2 ті самі формули MAG-022, з parity and no zero divisions for fixed j in the interior at sufficiently large m.

Точна арифметика в полі QQ(j) дає для r=res(3,-1,1-2j,3), до додавання db_(m+3):
[m^6]r=0, [m^5]r=0,
[m^4]r=-5(19j+2)/[82944(2j+1)].
Ці identities обчислено з малих поліноміальних kernels K_h та triangular recurrence, не з samples j. Детальний executable proof: MAG-026-general-offset-asymptotic.py, dictionaries power->QQ(j), assertions coefficients, actual branch set, V_j, sigma. Осьова корекція MAG-022 db_(m+3)=-m³/648+O(m²), її axis coefficient=-m/4+O(1), тому [m^4] поправки +1/2592. Отже виправлений residual coefficient normalized by N_m:
e_(j)= (22-31j)m^4/[82944(2j+1)]+O_j(m³).
У формулі MAG-025 V_j=-4 e_j/[(C-2j)(C+2j)β_(C-2j)] маємо denominator=m²/4*(1+O_j(m^-1)), бо β->1 при fixed j. Звідси
V_j/m²=(31j-22)/[5184(2j+1)]+O_j(m^-1), j>=1.
Для j=0 повний exact stencil дає V_0/m²->-11/2592, що також є наслідком V_1 та sigma_(m,0) MAG-022. Окремий full stencil check виконано при j=0,1,2,5,6; limits respectively -11/2592,1/1728,1/648,133/57024,41/16848.

Таким чином для кожного fixed j>=0:
sigma_(m,j)/(m² N_m) -> -25/[1728(2j+1)(2j+3)].
Відносно sigma_(m,0): limit=3/[(2j+1)(2j+3)]. Це теорема в зазначеній формальній схемі, не conjecture MAG-025. Формальна сума граничних відносних мод=3/2. Для actual finite sums маємо лише liminf sum_j |sigma_(m,j)/sigma_(m,0)| >=3/2 (за кожним скінченним prefix); рівності або рівномірної верхньої межі поки не встановлено.

## 3. Гармонічний хвіст і негативний результат для l1 оцінки

У D=m+4 divisible by 4 резонанс фіксує epsilon=H_C/B_C. За MAG-018 P_i=β_i(R_i-R_C)/(κ(D-2i)), i<C. Для i=C-2j, fixed j>=1, D-2i=4j. Тому
partial_(b_m)P_(C-2j)/(m² N_m) -> [ (31j-22)/(5184(2j+1)) +22/5184 ]/(4κj)
=25/[6912κ(2j+1)].
Спільне зміщення R від допоміжної gauge скорочується. Відносно central slope:
partial_(b_m)P_(C-2j)/sigma_(m,0) -> -3/[4κ(2j+1)].
При κ=-2/9 limit=27/[8(2j+1)]. Якщо центральний forcing g змінити компенсацією db_m=-g/sigma_(m,0), відповідний response per g має протилежний знак. Це response нового внутрішнього генератора, не самі повні координатні поправки.

Нехай J_m=(C-4)/2. Для будь-якого fixed K<=J_m,
liminf_(m->infinity) sum_(j=1..J_m) |partial_(b_m)P_(C-2j)/sigma_(m,0)| >= (27/8) sum_(j=1..K) 1/(2j+1).
Права частина необмежено росте при K->infinity. Отже нормована l1-норма response (незалежна half-profile, без подвійного counting antisymmetric pair) прямує до +infinity. Це строгий negative result: не існує рівномірної за m l1-оцінки внутрішнього генератора через один central forcing, отриманої тільки з цього compensation operator. Не доводить log m law без uniform j-range, не спростовує max-norm estimates, аналітичність самого Q або збіжність у меншому диску. Не доводить, що фізичні nonlinear forcings реалізують worst case. l1 loss може бути повільною і компенсуватися іншими властивостями. Ваги r^(D-2) на одному homogeneous block не змінюють relative half-profile norm; порівняння різних radius — інша задача.

## 4. Контроль на збережених точних фізичних чутливостях

З /tmp/mag021-slopes.log (QQ, попередній MAG-021) перераховано actual sums. Для i=C-2j, difference d=R_i'-R_C'=-sum_(k=0..j-1) sigma_(m,k), p_i=β_i d/[4κj sigma_(m,0)], exact Fraction. Результати:
m | sum |sigma_j/sigma_0| | sum |p_i| | max |p_i|
8 | 1.000000 | 0.452009 | 0.452009
12 | 1.979585 | 0.623124 | 0.622222
16 | 1.950730 | 0.771362 | 0.719105
24 | 1.950527 | 0.986901 | 0.829427
32 | 1.963879 | 1.149351 | 0.891766
48 | 2.131303 | 1.393339 | 0.960545
64 | 2.223936 | 1.576692 | 0.997872
Це reanalysis, не новий повний physical jet. Зростання l1 P узгоджується з теоремою; finite sums sigma перевищують 3/2, тому не можна без uniform estimate замінювати їх сумою pointwise limits. Не робимо висновку про асимптотику max norm з цих чисел.

## 5. Відтворюваність і подальший крок

Локально виконано /tmp/mag026-asym.py, /tmp/mag026-general.py з символічним j, QQ.frac_field, exact arithmetic; усі assertions PASS, branch set {1-2j,1+2j}. Окремий запуск повного /tmp/mag025-stencil.py (тільки визначення та п'ять exact limits) PASS. Перерахунок логів MAG-021 через Fraction виконано. Збережено [символічний proof](../scripts/MAG-026-general-offset-asymptotic.py) (завантажує kernels з MAG-022, optional --exact-check) та [перерахунок норм](../scripts/MAG-026-profile-norms.py). Локальні еквіваленти виконано; репозиторні обгортки окремо не запускали. Нових фізичних джетів, незалежних F^4 compositions, траєкторій цього разу немає. D30 залишається лише виміряним залишком MAG-025.

Наступний bounded direction: довести рівномірний контроль для growing j (наприклад j<=m^δ, оцінити log m loss, tail з binomial weights) і з'ясувати, чи фізична структура nonlinear convolution MAG-016 дозволяє використати weighted coefficient norms або radius loss для компенсації гармонічного хвоста. Альтернатива — багатопараметричне керування b20,b24 із захистом нижчих блоків. Повна аналітичність OPEN.
