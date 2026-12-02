# 82. Потік через раціональні часткові бар'єри поблизу золотої кривої

2026-12-02. Продовження 79–81. PROVEN: тотожність орієнтованих площ двох замикальних стрічок і різниці дій. NUMERICAL: геометричний односторонній потік через конкретні раціональні бар'єри; збіг з action gaps у перевірених випадках. OPEN: ірраціональний cantorus flux, мінімізуючі/minimax гілки, незалежна квантова перевірка переходу. Не виведення фундаментальної ℏ.

## 1. Побудова та точна тотожність

Карта f=sin, G=F^5, (P,Y) canonical (78–81). Для пари q-періодичних орбіт A,B карти G з локальним winding −p/q, p,q coprime, розташуємо 2q точок у циклічній послідовності A_i,B_i,A_(i+1), де G діє перестановкою i→i−p mod q. Індекси визначаємо через rational phase ordering; перевіряємо, що інтерпольована межа проста. Для кожного з двох типів дуг A_i→B_i та B_i→A_(i+1) вибираємо одну сполучну дугу, решту одержуємо її образами/прообразами G. Для непарних q використано ступені G^j, j=−(q−1)/2,…,(q−1)/2. Отже всі дуги переходять в наступні точно, крім однієї seam для кожного типу. Не вимагаємо, щоб ці дуги були інваріантними многовидами. Потрібна регулярна область визначення карти, проста замкнена межа та її простий образ.

Нехай λ=P dY, G^*λ−λ=dL_G (на regular chart). За 80, L_G=Σ L(t_j,t_(j+1))+sqrt(1−P_5²)−sqrt(1−P_0²), t=arcsin P+Y, L(t,t')=2Φ((t+t')/2)−kΦ(t), Φ=1−cos t. Знак boundary correction випливає з P dt=P dY−d sqrt(1−P²). Для дуги c від A до B,
$$\int_{G^q c-c}\lambda=L_{G^q}(B)-L_{G^q}(A)=W_B-W_A.$$
Оскільки кінці на періодичних орбітах, boundary corrections telescope, W_A,W_B — саме дискретні дії з 80. Для двох seam-стрічок знакові площі протилежні й модулі |ΔW|. Це доведення signed area, не автоматична рівність total one-sided flux: при перетинах/перекриттях потрібні геометричні перевірки. Якщо seam-стрічки прості, не мають взаємних перекриттів та утворюють відповідно вихідну й вхідну області, Φ_out=Φ_in=|ΔW|. Це спеціалізація відомого action-flux principle, не нова загальна теорема.

Для області D з такою межею визначимо незалежно геометричний потік Φ_out=Area(GD\D), Φ_in=Area(D\GD). Для точної area-preserving карти вони рівні; polygon approximation дає невеликий дисбаланс. Дві сполучні дуги вибрано з детермінованого набору кандидатів, щоб мінімізувати виміряний потік (не підганяли до ΔW). Не стверджувати, що знайдено глобально мінімальний бар'єр.

## 2. Чисельний протокол

Завантажено фактичні локальні результати Research 80 mpcrit.out (42-digit shooting roots та ΔW). Прямі дуги: періодичні орбіти генеруємо в float64, сортуємо за індексом (−p j) mod q, cyclic alignment B мінімізує Σ|A_i−B_i|², вибір серед зсувів −1,0,1 за мінімальною довжиною простої polygon. З'єднуємо точки відрізками; дискретизуємо кожний відрізок m=8,32,128,512, будуємо GD; Shapely polygon differences після віднімання центра.

Динамічні дуги: вибір anchors a (парні індекси, step=2 max(1,q//5)) і b=a±1 mod 2q. Для m=65 будуємо forward/backward iterates кожної anchor-дуги. Перевірка polygon validity (D і GD). Мінімізуємо Φ_out серед допустимих пар anchor, потім збільшуємо m=65,129,257,513. На endpoints фіксуємо фактичні periodic vertices після вимірювання накопиченого drift, оскільки різні дуги в exact arithmetic мають спільні кінці; це чисельна корекція, не сертифікований метод. Для n1885 k1.4975 повторено у np.longdouble (розрахунок геометрії до clipping), m до1025; Shapely працює float64. Контроль q377 на k1.4974 не доведено для динамічних дуг, не включено в таблицю. Початковий extended запуск без приведення до float64 для Shapely не пройшов, виправлено. Не interval arithmetic.

## 3. Геометричні результати

n=5q — період F. Таблиця для k=1.4975 (вище чисельного кандидата на критичність 80).
|n|straight Φ_out (m512)|dynamic Φ_out (m513)|42-digit absolute action gap|
|---:|---:|---:|---:|
|275|2.51751080798e−7|4.49521153022e−9|4.49529379553e−9|
|445|1.01000436412e−7|1.25005168041e−9|1.25006070545e−9|
|1165|2.52718872251e−8|2.73311070521e−10|2.73313049103e−10|
|1885|1.84005755252e−8|2.08939569015e−10|2.06431695868e−10|

Останній рядок longdouble m1025: Φ_out=2.089834805684287e−10, Φ_in=2.0899745959565714e−10, ratio Φ_out/|ΔW|=1.012361399687894, ratio in=1.0124291171339466. Endpoint drift decreased from 2.820033095929375e−10 to 9.69847032544768e−14. Отже надлишок ~1.24% не усувається розширеною точністю. Ймовірна причина recrossing / non-simple individual seam ribbon; топологію кожної seam окремо ще не класифіковано. Не заявляти рівність flux для цього випадку. Для інших трьох n відносна розбіжність Φ_out з ΔW <1.84e−5.

|k|n|Φ_out dynamic m513|ratio to absolute action gap|
|---:|---:|---:|---:|
|1.4974|275|1.10758015303228e−9|.999996796943|
|1.4974|445|1.18381451427981e−10|.999993470273|
|1.4974|1165|5.66637614895869e−13|1.00065106239|
|1.49746|275|2.60951187673506e−9|.999996669440|
|1.49746|445|5.00735607081965e−10|.999995878585|
|1.49746|1165|2.66031775752918e−11|.999995815340|
|1.49746|1885|6.12436378692852e−12|.999971256884|

Для k=1.49746 n275 straight Φ_out=2.25475762355e−7 (ratio 86.4 відносно ΔW); n445 straight=8.57739491261e−8 (171.3). Отже простої polygonal interpolation недостатньо навіть при високому q. На малих flux не використовувати float64 subtraction of total actions, оскільки catastrophic cancellation. При k1.4974 n1885 gap~1.15e−14, straight flux~4.17e−9, але динамічний потік не виміряно на цьому рівні. Геометричне зіставлення і high precision action calculation — незалежні чисельні методи, хоча periodic vertices спільні. Не доведено мінімальність і збіжність rational approximants до ірраціонального cantorus. Ненульовий rational flux можливий і при існуванні сусідньої irrational torus.

## 4. Характерний масштаб перенесення та квантовий бар'єр

Для кожної конкретної області D (одне повернення G) ймовірність виходу за один крок для рівномірної початкової міри дорівнює p_exit=Φ_out/S_D. Не припускаючи mixing, union bound gives P(first exit ≤T)≤min(1,T Φ_out/S_D): кожна множина стартів, які перетинають бар'єр на заданому кроці, має площу не більшу за Φ_out. Отже для половини початкової міри час виходу ≥S_D/(2Φ_out) (з цілими кроками відповідно). Не ототожнювати S_D/Φ_out з actual mean escape time; trapping in regular subregions можливе.

Класичний кандидат на transport quantum crossover: ℏ_Φ=Φ_out/(2π). Це не виведення ℏ, а масштаб, на якому quantum cell equals flux; known criterion for isolated partial barriers. Для k1.4975 n1885, S_D≈.00028028618, Φ_out≈2.09e−10, p_exit≈7.46e−7, S_D/(2Φ_out)≈6.71e5 returns G. ℏ_Φ≈3.33e−11 (J_gold near kcrit≈4.38e−5, ratio ~7.6e−7). Чисельні масштаби для інших n:
|n|ℏ_Φ approximately|N global FFT, box1.25|memory of one complex128 vector|
|---:|---:|---:|---:|
|275|7.15e−10|3.49e9|55.9 GB|
|445|1.99e−10|1.26e10|201 GB|
|1165|4.35e−11|5.75e10|920 GB|
|1885|3.33e−11|7.52e10|1203 GB|

N≈2 box/ℏ from 81, excluding FFT workspaces and multiple vectors. This is a concrete computational blocker, not failure of physical hypothesis. No quantum transfer experiment at ℏ~ℏ_Φ performed. Even a short-time global FFT test is beyond current environment, and long-time mixing may require more resources. Proposed alternative: microlocal moving FFT grids around seam, symplectic squeeze to resolve narrow lobes, compare actual quantum evolution and phase-space localization with fixed h/Φ while varying k; independent controls for flux and artificial boundary leakage. For long-time universal localization need well-defined inside/outside chaotic regions, normalization and possible interfering pathways, not just coherent probe crossing. Do not claim one-step transfer equals long-time localization. Could first benchmark larger flux / lower-period partial barrier, not conflate with golden cantorus.

## 5. Literature / scope / reproducibility

MacKay, Meiss, Percival, Transport in Hamiltonian systems, Physica D 13 (1984), DOI 10.1016/0167-2789(84)90270-7 (publisher abstract checked: flux through cantori gaps and action differences). J.D. Meiss, Thirty Years of Turnstiles and Transport, Chaos 25 (2015), DOI 10.1063/1.4915831, arXiv:1501.04364 (abstract checked). Michler, Bäcker, Ketzmerick, Stöckmann, Tomsovic, Universal Quantum Localizing Transition of a Partial Barrier in a Chaotic Sea, PRL 109,234101 (2012), DOI 10.1103/PhysRevLett.109.234101 (abstract checked). These establish context; no claim of priority for flux/action or quantum transport criterion.

Executed /tmp/klin82/flux.py, barrier.py, extended.py with NumPy 2.3.5, SciPy 1.17.0, Shapely 2.1.2. Consolidated code with exact decimal seed data from Research 80 stored in research/scripts/82/flux.py (same geometry algorithms, standalone input, not verbatim local files). OPENBLAS_NUM_THREADS=1 python research/scripts/82/flux.py. Actual computations listed above; no random seeds. Need prove/verify limiting orbit branch ordering, minimizing properties, irrational limit and isolate chaotic regions. No manuscript changes, no physical lens branch audit.
