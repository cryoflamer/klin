# 73. Тунельна дія, ширина мультиплетів і перехід секстет–триплет

2026-12-02. Продовження 72. PROVEN: елементарні інтеграли дії та зв'язок із фазовою площею в кутовій моделі. FORMAL: провідна WKB-амплітуда та tight-binding crossover. NUMERICAL: високоточний спектр саме ротатора, не фізичного клина.

## 1. Дії

L=−h²∂θ²+V(θ), V=cos6θ−4ρ sin3θ, h=√η=2√b ℏ/√W, W=d r0⁶, r0²=Cε/(2b), ρ=κδ/(4d r0³), f=0 для розрахунків. Позначимо r=|ρ| (не фазовий радіус). Зміщення θ дозволяє взяти ρ≥0 та мінімум у θ=0, V=−cos6θ−4r cos3θ. При r=0 k(θ)=√(V−Vmin)=√2 sin3θ між 0 і π/3; S6=2√2/3. При r>0 сусідні глобальні мінімуми розділені 2π/3, k=2√2 sin(3θ/2)√(cos²(3θ/2)+r). Заміна u=cos(3θ/2) дає
S3=(4√2/3)∫_(−1)^1 √(u²+r) du=(4√2/3)[√(1+r)+r asinh(1/√r)].
S3(0+)=2S6. Це інтеграл при енергії дна, не при фактичній енергії основного стану. Експонента в початкових одиницях S/h=S_phys/ℏ, S_phys=√W S/(2√b). При ρ=0 S_island (72)=2 S_phys, отже ΔE_6∝exp(−S_island/(2ℏ)) з алгебраїчним множником. При ρ≠0 площа мілкого острова і дія між глибокими ямами — різні величини; на |ρ|=1 перша зникає, друга залишається гладкою. Немає сингулярності S3 на класичному порозі.

## 2. WKB-передмножник (формальний)

Для сусідніх еквівалентних глобальних мінімумів 0,L, ω=√(V''(0)/2)=3√[2(1+r)], k=√(V−Vmin), x=L/2. Нормована локальна основна функція має провідний хвіст
ψ(x)~(ω/(πh))^(1/4) √(ω x/k(x)) exp[(1/2)∫_0^x(ω/k(s)−1/s)ds − (1/h)∫_0^x k(s)ds].
Це випливає з WKB transport 2k A'+(k'−ω)A=0 та узгодження з гаусовою функцією. Потоковий матричний елемент між двома ямами t~2h k(x) ψ(x)^2. Отже t~2ω^(3/2)√h/√π × B × exp(−S/h), B=x exp[∫_0^x(ω/k−1/s)ds]. При ρ=0 первісна log tan(3s/2), B=2/3. При r>0 первісна −atanh(√(1+r) u/√(u²+r)), B=(4/3)√((1+r)/r). Періодичний ланцюг N=6 або N=3 еквівалентних ям при f=0 має провідні E_j=E_loc−2t cos(2πj/N). Тому ширина Δ6~4t, Δ3~3t. 
Δ6~C6√h exp(−S6/h), C6=16ω^(3/2)/(3√π), ω=3√2.
Δ3~C3(r)√h exp(−S3(r)/h), C3(r)=8ω^(3/2)/√π √((1+r)/r).
Усі ширини тут в одиницях W; для Hrot множити на W. Формули для фіксованого r>0, h→0 (не рівномірні при r→0). Строгий контроль залишку WKB не проведено. При ненульовій граничній фазі f hopping phases зсувають аргументи cos на 2πf/N; ширина залежить від f, експонента для фіксованого r не змінюється у цій моделі. f фізичного клина не встановлено.

## 3. Високоточний розрахунок

Виконано /tmp/klin73/tunnel.py та окремі контрольні запуски для збільшеного cutoff і crossover; об'єднано у research/scripts/73/tunnel.py, OPENBLAS_NUM_THREADS=1 python research/scripts/73/tunnel.py. NumPy 2.3.5, SciPy 1.17.0, mpmath 1.3.0; детерміновано, mp.dps=100. Зсунутий потенціал має дійсні Fourier coefficients −1/2 на ±6, −2r на ±3. Блоки m mod 6 або 3, з time reversal при f=0 залишено незалежні представники. Для основного рівня кожного блока double precision estimate eig_banded, bracket ±1e−8, перевірка інерції на кінцях, bisection до 1e−92 за знаками діагональних pivots banded LDL^T. Не сертифікована інтервальна арифметика. Початковий cutoff |m|≤180 виявився недостатнім при r=.5,1 і h=.025; саме похибка відсікання імітувала розщеплення. Збільшено до M420,480, результати нижче скориговані; контроль інших випадків M180→240. При h=.025:
|r|S|Δ чисельно|Δ exp(S/h)/√h|C аналітично|
|---:|---:|---:|---:|---:|
|0|.94280904158206|1.6991450613e−16|25.67621615|26.29530244756|
|.1|2.3299903082184|7.36489464023e−40|139.4035662|140.510987481255|
|.5|3.3900637293942|1.8506489618449e−58|91.1576000218|92.5973378753391|
|1|4.3286006403739|9.344392689384e−75|92.6991977708|93.8116822853606|
Relative cutoff error in width at h=.025: 7.22e−46,1.17e−20,6.18e−43,0 (within bisection), respectively. Not proof of all digits. At h=.1 widths: 6.02273627004e−4,3.23411234757e−9,5.18827197754e−14,4.48785393521e−18. At h=.06: 9.09506935858e−7,4.5942549547e−16,6.32178630003e−24,1.04057125918e−30. At h=.04: 2.93529229116e−10,1.39749018532e−24,2.81499628072e−36,1.85252870209e−46. At h=.03: 9.94018284555e−14,4.48745007316e−33,1.3205824596704e−48,3.4807755706079e−62 (latter two M480). Agreement of rescaled prefactors improves with h.

## 4. Crossover секстет→два триплети

При r настільки малому, що r~t6(h), треба використати 6 локальних станів, а не три незалежні глибокі ями. Провідна alternating tight-binding model: site energies E_loc±Δ, Δ=4r (половина різниці дна); hopping t=t6(h). Для 3 двоатомних комірок k_j=2πj/3:
E_±(k)=E_loc±√(Δ²+4t²cos²(k/2)).
At f=0 gap між трійками =2√(Δ²+t²), ширина кожної =√(Δ²+4t²)−√(Δ²+t²). При Δ≫t ширина~3t²/(2Δ), gap~2Δ. Це окремий подвійний масштаб r→0, h→0; не підміняти формулою fixed-r WKB. При r/t bounded hopping changes negligible in limit; onsite correction Δ=4r(1+O(h)) from harmonic localization. 
Numerical control: actual t=width6(r=0)/4, r=k t/4, k=0,.1,1,5,20. Full Fourier real symmetric matrix |m|≤120, double precision; h=.1,.06, first 6 levels. At h=.06, k=1 gap/t=2.78138197 vs 2.82842712, lower width/t=.83056831 vs .82185442; k=5 gap/t=9.86925208 vs 10.19803903, width/t=.29514133 vs .28614529; k=20 gap/t=38.70961353 vs 40.04996879, width/t=.07733916 vs .07476685. At h=.1, k=1 gap/t=2.74703997, width/t=.83474809. Finite-h deviations (especially onsite bias) expected; no rigorous error bound. Crossover when 4|ρ|~t6, exponentially smaller than |ρ|=1. In wedge geometry δ=(4d r0³/κ)ρ. Hence |δ|_cross~(d r0³/κ)t6. Not a sharp phase transition.

## 5. Literature and scope

After x=(3θ−π/2)/2 the rotor is a Whittaker–Hill equation, known family (NIST DLMF §28.31 https://dlmf.nist.gov/28.31; Simon, Semiclassical analysis of low lying eigenvalues III, 1984, abstract on ground-state band width https://www.sciencedirect.com/science/article/pii/0003491684901258). Simon full text not accessed; general semiclassical result not claimed new. Specific geometric origin and quantitative wedge relation need priority audit. No new calculation of full Floquet or exact physical spectrum, nor proof of stability or tunneling on times exp(S/h) for exact map. Polynomial/rotor errors can exceed exponentially small splitting; extremely precise rotor eigenvalues are not evidence of comparable accuracy for physical billiard. Manuscript unchanged.
