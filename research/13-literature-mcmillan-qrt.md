# 13. Бібліографічний аудит: McMillan, QRT, Arnold degeneracy

2026-12-01. Пошук за ключовими словами alternating McMillan map, QRT involutions, standard-type maps, degenerate 1:4 resonance, pensive/puck billiard + lemon/lens/resonance. Це огляд знайдених джерел, не доказ абсолютного пріоритету. Нові фізичні виведення документів 11–12 ще потребують незалежної перевірки.

## Точна математична спорідненість

У стандартній формі M_f(p,q)=(q,f(q)-p):
$$T_{A,B}=M_B\circ M_A.$$
Це безпосередня підстановка. Отже загальний двофункціональний клас — двокрокове відображення стандартного типу з почерговою зміною сили. Не заявляти його як новий абстрактний клас. Інтегровні McMillan maps мають спеціальні функції, довільні A,B не гарантують інтегровності.

- Zolkin, Nagaitsev, Morozov, Dynamics of McMillan mappings I. McMillan multipoles, Physica D 476 (2025), 134620. https://doi.org/10.1016/j.physd.2025.134620 — стандартна форма, інтегровні раціональні сили, twist coefficients, accelerator optics.
- Suris, Integrable mappings of the standard type, Functional Analysis and Its Applications 23 (1989), 74–76. https://www.mathnet.ru/eng/faa1009 — інтегровні карти стандартного типу; перевірити точні припущення перед застосуванням до наших двокрокових карт.
- Field, Quantized alternating integrable mappings, J. Difference Equations and Applications 12 (2006), 125–131. https://doi.org/10.1080/10236190500467661 — квантова версія alternating McMillan map. Це свідчення попереднього вивчення почергових карт, не повна класифікація довільних A,B.
- Quispel, An alternating integrable map whose square is the QRT map, Physics Letters A 307 (2003), 50–54.
- Quispel, Roberts, Thompson, Integrable mappings and soliton equations, Phys. Lett. A 126 (1988), 419–421, https://doi.org/10.1016/0375-9601(88)90803-1; part II, Physica D 34 (1989), 183–192, https://doi.org/10.1016/0167-2789(89)90233-9.
- Hone, QRT maps and related Laurent systems, https://doi.org/10.1016/j.aam.2017.12.006 — §6.3, рівняння (75)–(77), горизонтальна і вертикальна заміна коренів біквадратичної кривої. Сума коренів дає p'=-b(q,λ)/a(q,λ)-p; залежність від параметра рівня може бути істотною. Аналогія не означає, що наші нераціональні карти є QRT.
- Tsuda, Integrable mappings via rational elliptic surfaces, J. Phys. A 37 (2004), 2721–2730, https://doi.org/10.1088/0305-4470/37/7/014.

Для F_{f,k} маємо спеціальний зв'язок A(q)=k f(q), B(p)=2f^{-1}(p). При k=1 A(B(p)/2)=p, B(A(q))=2q. Цей зв'язок породжує точні осі періоду 4 у (X,Y). Шукати пріоритет саме цього підсімейства, а не композиції інволюцій.

## Сильний резонанс 1:4

- Gonchenko, Gonchenko, Ovsyannikov, Vieiro, On local and global aspects of the 1:4 resonance in the conservative cubic Hénon maps, Chaos 28 (2018), 043123. https://arxiv.org/abs/1711.09447 — Arnold degeneracy: модулі першого twist та резонансного коефіцієнтів рівні; інший тип виродження — зникнення резонансного коефіцієнта.
- Gelfreich, Gelfreikh, Unique resonant normal forms for area-preserving maps at an elliptic fixed point, Nonlinearity 22 (2009), 783, https://doi.org/10.1088/0951-7715/22/4/006.
- Gelfreich, Gelfreikh, Unique normal forms near a degenerate elliptic fixed point in two-parametric families of area-preserving maps, Nonlinearity 27 (2014), 1645, https://doi.org/10.1088/0951-7715/27/7/1645. Перевірити їхній тип виродження, не ототожнювати автоматично.
- Gelfreich, Gelfreikh, Unique normal forms for area preserving maps near a fixed point with neutral multipliers, https://arxiv.org/abs/0912.2922.

H4=u²v²=r⁴(1−cos 4θ)/8 має рівні модулі радіальної та кутової частин — квартічне виродження Арнольда. Для H4=u²v²+ε(u⁴+v⁴), H4=r⁴[1+6ε+(2ε−1)cos4θ]/8. Додатне ε знімає це виродження, але саме по собі не доводить нелінійну стійкість чи інтегровність. Новизна потенційно у фізичному механізмі керування ε через закон зсуву, не в загальній теорії.

## Фізична література

- Dullin, Richter, Wittek, A two-parameter study of the extent of chaos in a billiard system (1996), https://doi.org/10.1063/1.166156 — безпосередня попередня феноменологічна аналогія клина та кругових більярдів. Резонанси до 6-го порядку; не заявляти новизну самої аналогії.
- Dullin, Linear stability in billiards with potential, Nonlinearity 11 (1998), 151, https://doi.org/10.1088/0951-7715/11/1/010 — загальна лінеаризація, матричний підхід.
- Jin, Zhang, Birkhoff Normal Form and Twist Coefficients of Periodic Orbits of Billiards, https://arxiv.org/abs/2108.12098, додаткові обчислення https://math.ou.edu/~pzhang/Files/twistCoeff.html.
- Drivas, Glukhovskiy, Khesin, Pensive Billiards, Point Vortices, and the Silver Ratio, Forum Math. Sigma 13 (2025), e171, https://doi.org/10.1017/fms.2025.10119. Пошук слів lemon, lens, resonance у доступному HTML журнального тексту не дав збігів. Автори встановили симплектичність, варіаційний принцип, twist умови, періодичні орбіти та результати для диска/багатокутників. Не знайдено конкретного розкладу резонансної pensive-лінзи з документа 12. Відсутність збігів не виключає інших праць або іншої термінології.

## Висновок для пріоритету

Відоме: композиції антисимплектичних інволюцій, стандартні та почергові McMillan maps, QRT, формальні резонансні нормальні форми, виродження Арнольда, pensive billiards та порівняння хаосу клина й кругових меж.
Кандидати на новизну: точні фізичні координати клина та лінзи з A=kf, B=2f^{-1}; металеві фактори (61),(59) та їхня фізична інтерпретація; конкретне представлення pensive-лінзи, зняття/відтворення виродження через зсув; спеціальні теореми для підсімейства з точними сімействами періоду 4. Незалежний аудит та повний пошук пріоритету не завершені.
