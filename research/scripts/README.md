# Скрипти
Python 3, sympy, mpmath.
- python verify_universal_resonance.py — загальна H8.
- python verify_resonance_degree12.py 11 — H12, аргумент 15 — H16.
- python klin_complex_periodic.py --n 16 32 64 128 --digits 260 — комплексні орбіти; швидка перевірка --n 16 --digits 85.
Код збережено з попереднього чату, не новий повний прогін. Чисельні цикли не інтервально сертифіковані.

- `node verify_wedge_branches.mjs` — перевірка формул розділу 5 за незалежним перебором коренів рівнянь польоту, включно з вертикальними стінками та нахиленими клинами. Детермінована сітка 99 × 99 на кожній стінці для десяти пар кутів; виключаються стани поблизу дотикання або одночасного зіткнення. Функцію `verify` виконано в JavaScript-середовищі під час аудиту (не окремим процесом Node.js). Результат: `{"states":196016,"excluded":4,"branches":[27444,70564,77262,20746],"maxD":2.6645352591003757e-15,"maxTau":4.3642867098014904e-13,"maxHeight":1.3779667511204519e-14,"tilted":49005,"upright":58802,"vertical":39204}`.

- `node verify_central_orbit.mjs` — section 6: physical existence, ballistic return, central Jacobians by centered finite differences (step 1e-6 min(d,2-d)), determinant and full return trace, figure 5 Bezier controls rounded to 10 decimals. Function executed in JavaScript tool environment; standalone Node process not run. Result: `{"tested":20,"invalid":1,"maxOrbit":2.6645352591003757e-15,"maxJac":9.798001077143681e-9,"maxDet":2.220446049250313e-16,"maxReturnTrace":2.6570243782941816e-9,"maxBezier":4.726341540362e-11}`.

- `node verify_resonance_diagram.mjs` — перевірка факторизації, геометричної формули, резонансних кривих і степенів редукованої матриці (n=3..30). `node verify_resonance_diagram.mjs --tikz` відтворює TikZ рисунка 6. Виконано функцію `generate` у JavaScript-середовищі; окремий процес Node.js не запускався. Результат: `{"points":2534,"maxFactor":1.4551915228366852e-11,"maxGeom":4.799672051877967e-12,"maxContour":1.2130469961846302e-8,"maxMetal":8.615330671091215e-14,"maxPower":7.402967128200544e-13}`.

- `node verify_nonlinear_resonance.mjs` checks the exact local map against physical first-hit ballistic propagation, invariant density, golden cycles and monodromy; `--tikz` emits Figure 7. The generator function was executed in JavaScript in this turn, not as a standalone Node process. Statistics: `{"beta":94.42730338652612,"K":0.25000000000000006,"physicalSteps":96597,"points":4007,"exits":87,"maxMap":7.771561172376096e-16,"maxCycle":1.8041124150158794e-16,"maxShear":2.220446049250313e-16,"maxArea":4.440892098500626e-16,"panels":[{"count":776,"escaped":36},{"count":650,"escaped":16},{"count":1692,"escaped":0},{"count":889,"escaped":35}]}`.
- `python verify_resonance_jets.py` checks the exact Taylor jets by formal scaling in SymPy; equivalent symbolic calculations for both jets were executed independently in Python in this turn.

- `python verify_shifted_lens.py` — точні формальні коефіцієнти H4 та H8 для сконструйованої лінзи зі зсувом, контрольні значення клина й звичайної лінзи, два точні розв'язки для K=−25/48. Основний алгоритм виконано в Python/SymPy у полях Q і Q(b); оформлена версія містить додаткові assert. Див. документ 20.

- `python verify_shifted_lens_higher.py --mode exact` — точні коефіцієнти до H16, `--mode modular` — сертифікат ненульовості чутливості H20, `--mode numeric` — кандидат h12 (85 знаків), `--mode full20` — довгий прямий точний розрахунок (не завершений у доступному ліміті). Окремі алгоритми виконано, об'єднану CLI-версію не проганяли. Див. документ 21.

- `python verify_shift_sensitivity.py` — зважений джет у Q(a,b), відтворення H8, прямі модульні перевірки формули чутливості для H20 і H24. Python 3.13.5 / SymPy 1.14.0; виконано еквівалентні окремі розрахунки, об'єднану версію ще не проганяли. Очікувані модульні нахили 354687, 32256 за модулем 1000003. Див. документ 22.

- `python research/scripts/verify_quantum_inverse.py` (з кореня репозиторію) — детермінований підбір 6 і 12 власних фаз квантової карти лінзи під осцилятор та нулі Ai, перевірка спектральної чутливості, негативний контроль перенесення на інше ℏ_eff. Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0; скрипт виконано, десять підборів з max нев'язкою ≤4.55e−12 рад. JSON-вивід містить усі коефіцієнти й діагностику. Див. документ 23.

- `python research/scripts/verify_quantum_constrained.py --order 16` — повні трьохфазові підбори з фіксованим H16; `--order 16 --phases 6 --scale .001 --N 95` — локальна зміна шести фаз та негативний контроль; `--order 20 --scale .1` — локальний підбір з компенсацією H20; `--order 20` — негативний контроль повної цілі. Остаточний скрипт виконано в Python 3.13.5/NumPy 2.3.5/SciPy 1.17.0. Для класичного контролю: збережи вивід `--order 20 --scale .1` у файл results.txt, запусти `python research/scripts/check_quantum_constrained_classical.py results.txt`. 85-знаковий розрахунок виконано з еквівалентним локальним модулем calc; адаптовану CLI-версію окремо не запускали. Див. документ 24.

- `python research/scripts/verify_shifted_wedge_quartic.py` — символічний розклад чотирьох ітерацій золотого клина зі зсувом до кубічного степеня, перевірка H4 і двох факторизацій. Еквівалентний розклад та інтегрування виконано в SymPy; оформлений скрипт із додатковими assert окремо не запускався. Див. документ 25.

- `python research/scripts/verify_shifted_wedge_cycles.py` — 4804 фізичні переходи й монодромія точного захищеного сімейства (похибка ≤8e−15). `python research/scripts/verify_shifted_wedge_quantum.py` — 18 підборів фаз при обмеженні класичного джета H20, H40 або точно незмінній локальній карті для гладкого cutoff, 16 успіхів і два негативні тести; перевірка симетрій та рангу. Обидва скрипти виконано в Python 3.13.5/NumPy 2.3.5/SciPy 1.17.0. Див. документ 26.

- `python research/scripts/verify_universal_sensitivity.py` — незалежна модульна перевірка універсальної чутливості H8–H20; `python research/scripts/verify_universal_quantum.py` — 10 квантових підборів зі збереженням H20/H40 (7 успішних); `python research/scripts/verify_universal_compensated.py` — 4 успішні підбори з низькими вільними h_j та компенсацією H8. Усі CLI-скрипти виконано окремими процесами. Квантові скрипти виводять діагностику JSON. Див. документ 27.

- `python research/scripts/verify_universal_convergence.py 6` — точний раціональний контроль трьох рекурсій до H24, новий коефіцієнт c6 та порівняння поправок. Окремі серії even/odd та mixed успішно виконано до m=6; об'єднана версія зупинена лімітом після even/odd m=6. Порядок 7 не завершився в доступному ліміті. Див. документ 28.

- `g++ -O3 -std=c++17 -DNATIVE_QUAD verify_universal_fast.cpp -lquadmath -o /tmp/klin-fast` (з research/scripts); `/tmp/klin-fast 10 four .01 universal_four_quad_checkpoint.txt` — останній перевірений крок H40 з відновленням. Без checkpoint: `/tmp/klin-fast 9 four .01`; mode mixed — два коефіцієнти, mode four — чотири. Чисельна арифметика, не точні дроби. `OPENBLAS_NUM_THREADS=1 python verify_smooth_grid_invariance.py` — точна раціональна компенсація H8, чисельний контроль гладкої модифікації та побітова рівність двох скінченних квантових матриць. Див. документ 29.

- `python research/scripts/verify_oscillator_inverse.py` — символічна перевірка точного лінійного розв'язку і локальної першої стаціонарно-фазової поправки для логарифмічної f, чисельний контроль шести інтегралів. Виконано окремим процесом, SymPy 1.14.0/NumPy 2.3.5/SciPy 1.17.0. Див. документ 30.

- `python research/scripts/verify_anharmonic_inverse.py` — точний символічний розрахунок першої та другої формальної фазових поправок для довільного n і нерезонансного кута; SymPy 1.14.0, виконано, усі assert пройшли. Див. документ 31.

- `python research/scripts/verify_oscillator_wall.py` — точні моменти квартічної твірної функції хорди, нульовий перший twist і резонансна перешкода при 1:4; виконано еквівалентний код у SymPy 1.14.0, усі assert пройшли. Див. документ 32.

- З research/scripts: `OPENBLAS_NUM_THREADS=1 python klin_wall_hom.py 39` — розклад стінки до y^40; `OPENBLAS_NUM_THREADS=1 python klin_wall_fit9.py` — Padé-анзаци, holdout, геометрія та 1000 ударів. Обидва скрипти виконано локально. Див. документ 33 та Issue #3.

- `python research/scripts/verify_semicircle_oscillator.py` — незалежне векторне трасування 66660 фізичних ударів плюс окреме четверте повернення, точна півкругла реалізація універсальної карти; NumPy 2.3.5, виконано. Див. документ 34.

- `python research/scripts/verify_integrable_lens.py` — символічні тотожності обох інволюцій та незалежне трасування 90900 ударів зі спільним законом зсуву. SymPy 1.14.0, NumPy 2.3.5, виконано; див. документ 36 та Issue #4.

- `python research/scripts/verify_even_anharmonic.py` — точні формальні фазові поправки ε², ε⁴ при k=8/5, компенсація парними степенями і контроль монотонності Штурмом; SymPy 1.14.0, виконано. Див. документ 37.

- `python research/scripts/verify_two_potential_order8.py` — точна QQ_I компенсація ε⁶, ε⁸, ранги й корекція вільного напряму нижчих порядків; Python 3.13.5, SymPy 1.14.0, виконано. Див. документ 38.

- `python research/scripts/verify_exact_quantum_mcmillan.py` — відтворення виконаних символічних перевірок ядра і класичного дефекту та чисельної перевірки шести фаз Макміллана; див. документ 39.

- `OPENBLAS_NUM_THREADS=1 python research/scripts/verify_spheroidal_connection.py` — символьні параметри сфероїдального рівняння, cardinal test і незалежна перевірка двох фаз через коефіцієнти зв'язку; виконано. Див. документ 40.

- `OPENBLAS_NUM_THREADS=1 python research/scripts/verify_qrt_quantum.py` — символьні інволюції, калібрування та FD/FFT контроль шести спільних власних станів QRT. Виконано, див. документ 41.

- `OPENBLAS_NUM_THREADS=1 python research/scripts/verify_quantum_pentagon.py` — точні алгебраїчні перевірки та чисельне інтегрування похідної модульного дилогарифма; виконано, див. документ 42.

- `OPENBLAS_NUM_THREADS=1 python research/scripts/verify_programmed_kerr.py` — символьні тотожності трьох квадратур і чисельна діагностика Lie/Strang Kerr-синтезу, dim96/192; виконано, див. документ 43.

- `OPENBLAS_NUM_THREADS=1 python research/scripts/verify_pattern_kerr.py` — незалежні квадратури біортогональності та Fock-суми моментів Kerr; виконано, див. документ 44.

- `OPENBLAS_NUM_THREADS=1 python research/scripts/verify_pattern_newton.py` — точні матричні елементи, незалежна квадратура, Newton у компресіях 128–384, далекі резонанси й квартічна основа; виконано, див. документ 45.

- `46/experiment.py` і `46/validate.py` — continuation та двостінковий Newton, незалежний контроль фазових множників на координатній сітці; запуск послідовно з окремого робочого каталогу з OPENBLAS_NUM_THREADS=1. Див. документ 46. Виконано.

- `47/quartic.py` — сім розподілів квартічної основи, двостінковий Newton, DVR N128/384; запуск з окремого робочого каталогу, OPENBLAS_NUM_THREADS=1. Виконано. Див. 47.

- `47/nullspace.py` — після quartic.py; локальний constrained least squares нев'язки в K256, незалежний контроль N384/512, негативний результат ефективності. Виконано.

- `47/adaptive.py` — після quartic.py; Nfit192–512, контроль N768, M16. Виконано.

- `47/scale.py` — M24/32/48, Nfit256/512, контроль N768, виконано. Див. 47 §4.

- `47/cancel.py` — формальна Q2-компенсація та DVR M16–48, Nfit256/512, N768. Виконано до M48,N256; останній запуск M48,N512 перервано лімітом часу. Див. 47 §5.

- `47/cancel48.py` — завершення M48, Nfit256/512, контроль N768; виконано, див. 47 §6.

- `python research/scripts/48/third.py` — точна символьна рекурсія у Q(i,√201)[n], компенсація b³; виконано, див. документ 48.

- З research/scripts/49: `PYTHONPATH=../48 python higher.py 5` — точна символічна компенсація b⁴,b⁵, незалежна перевірка діагональних моментів та повторна фазова рекурсія; виконано, див. документ 49.

- З research/scripts/49: `OPENBLAS_NUM_THREADS=1 PYTHONPATH=../48 python test_orders.py` — DVR порівняння порядків 2–5 і корекція 48 рівнів із контролем N768; виконано, див. документ 49.
