# 57. Варіаційна оптимізація двох профілів при фіксованому куті

2026-12-02. Продовження 55–56. PROVEN (finite formal truncation): симетрія функціонала, строга локальна мінімальність симетричного розв'язку для достатньо малого масштабу при фіксованому N. NUMERICAL: від'ємна напрямна кривина, асиметричні локальні мінімуми в обмежених анзацах. NEGATIVE: погіршення на контрольних порядках 50 і 60. OPEN: нескінченновимірна оптимізація, збіжність, точна динаміка і спектр. Рукопис не змінено.

## Функціонал і масштабування

Конвенції 56. A_r=S_r/2+d_r, B_r=S_r/2−d_r. Кут θ0=2atan(1/2). S_r визначається з умови заданої формальної нормальної форми; d_r вільні. J_N=Σ_{r=1}^N h^(2r)(A_r²+B_r²)=Σ h^(2r)(S_r²/2+2d_r²), h=t0>0. У коді a_r=h^r A_r, b_r=h^r B_r, вхід d має масштабовані коефіцієнти h^r d_r. Це зважена норма коефіцієнтів, а не перевірена похибка динаміки на реальній області.

За перестановкою стінок S_r(d)=S_r(−d), J_N парний і d=0 стаціонарна точка. У скінченній рекурсії S_r є поліномом від d_j з вагою мономів ≤r (вага d_j=j); це випливає індуктивно з розкладу добутків, частотних зсувів і лінійного розв'язання з фіксованими знаменниками. У немасштабованих змінних
H_ij=4h^(2i)δ_ij+Σ h^(2r) S_r(0) ∂_i∂_j S_r(0).
Другий доданок ненульовий тільки при r≥i+j. У масштабованих координатах Hessian дорівнює 4 Id плюс скінченна сума O(h^(2r−i−j)); усі її степені додатні. Тому для кожного фіксованого N при достатньо малому h симетричне рішення — строгий локальний мінімум. Не встановлено рівномірного за N порога.

## Напрямна кривина

Рекурсію 56 перенесено в NumPy/Numba float64, компактні масиви коефіцієнтів; без fastmath. Для N40, h=.04,.06,.08,.1,.12 обчислено [J(d)−J(0)]/(h^j d_j)^2 при єдиному d_j=.01, j=1..5 (мінімальний масштабований крок 1e−11). Різницю обчислено стабільніше як (s−s0)·(s+s0)/2+||a−b||²/2, s=a+b. При h=.04,.06 усі п'ять значень позитивні (~2); це не повна перевірка Hessian. При h=.08 значення для j1..5: .88991947, −79.27843196, −883.51129244, −930.65166615, −1750.02830693. Для d3=.001, .005, .01 напрямний коефіцієнт при h=.08 відповідно −883.93206895, −883.83004530, −883.51129244. Нулі скінченно-різницевого коефіцієнта (Brent на [.06,.08], xtol 1e−10) h=.0736494160, .0736495310, .0736498903. Це чисельна ознака втрати локальної мінімальності, не сертифікований критичний h і не перший власний напрям повного Hessian.

## Скалярний пошук і контроль поза N

h=.08, N40. Початкове сканування 0 та 16 геометрично розташованих точок [.0001,2]; окремо d2,d3,d4,d5. Brent bounded між сусідніми точками навколо найкращої (xatol 1e−9). Для d4,d5 найкраща точка на межі 2; далі не оптимізовано. Для d2 мінімум ~.1250684604645121, J/J_sym=.9882860116353042. Для d3=.5291421683441748, J/J_sym=.9874219021575891. Симетрія дає також від'ємні знаки. Це локальні пошуки, не глобальні докази.

|N|J_sym|J_d3|J_d2|
|---:|---:|---:|---:|
|40|.0014520463341433196|.0014337823532807508|.0014350370802801654|
|45|.4113617980470192|.01438607083895865|not run|
|50|8812.71731646457|260445.663596957|7583808.752708247|
|60|3.759143354562281e12|1.4782588460481682e20|4.4711887980165454e21|

N40, norm of weighted coefficients 21..40: sym .004291423201263567, d3 .00007440137204791278, d2 .0003545508414472906. Max abs weighted coefficient at r40: sym .0028232362988113127, d3 .00004586727900485247, d2 .00021630139046486952. d3 close to resonance cancellation value .5346251081 from 56, but not identical.

## Five-control least squares

h=.08, N40, d1..d5 varied, later d=0. Scale physical d by (.003,.12,.53,2,8), residual vector [a,b]/sqrt(J_sym). SciPy least_squares, max_nfev35, ftol1e−11, gtol1e−9, xtol1e−10, diff_step1e−5. Start from d3=.53. Termination status2, 12 function evaluations reported, optimality2.8569e−8. Physical d (rounded): 8.64405998e−5, .00924997970, .208445606, −3.07472884, 8.26119621. J/J_sym=.9873614164407953.

|N|J_five|
|---:|---:|
|40|.0014336945252174118|
|45|.027578441686290135|
|50|595379.4980750105|
|60|3.504092397062592e20|

Norm weighted 21..40 .00003785593173218724. Second start from d2=.12 gave status2, 15 evaluations, optimality3.5806e−8, physical d ~8.09402181e−5,.00911281622,.181985101,−2.70949961,17.8354658, J/J_sym=.9873574131840017. Only N40 output (.001433688712303061) obtained before timeout; no holdout data for second start. Neither solve is claimed globally optimal.

## Reproduction and limitations

Executed opt.py, scan40.py (named test40.py during run), fit.py, multi.py (timed out during second holdout), local.py. Commands OPENBLAS_NUM_THREADS=1 python <file> from research/scripts/57. NumPy 2.3.5, Numba 0.65.1, SciPy 1.17.0. Deterministic starts, no random seed. Only float64 for new optimization; no independent higher precision or validated numerics. N40 symmetric a40/h^40 reproduces log10 modulus ~41.32715 from 56. Reported minima are of finite coefficient norms, not physical orbit errors. No new quantum calculations. At N50–60 the optimized profiles are worse than symmetric, so optimizing J_N alone does not establish convergence. Next: use bounded coefficient growth constraints or direct finite-domain invariance residuals at fixed θ, then independent holdout in action and angle; for quantum universal billiard direct spectral optimization is a distinct task.