# Скрипти
Python 3, sympy, mpmath.
- python verify_universal_resonance.py — загальна H8.
- python verify_resonance_degree12.py 11 — H12, аргумент 15 — H16.
- python klin_complex_periodic.py --n 16 32 64 128 --digits 260 — комплексні орбіти; швидка перевірка --n 16 --digits 85.
Код збережено з попереднього чату, не новий повний прогін. Чисельні цикли не інтервально сертифіковані.

- `node verify_wedge_branches.mjs` — перевірка формул розділу 5 за незалежним перебором коренів рівнянь польоту, включно з вертикальними стінками та нахиленими клинами. Детермінована сітка 99 × 99 на кожній стінці для десяти пар кутів; виключаються стани поблизу дотикання або одночасного зіткнення. Функцію `verify` виконано в JavaScript-середовищі під час аудиту (не окремим процесом Node.js). Результат: `{"states":196016,"excluded":4,"branches":[27444,70564,77262,20746],"maxD":2.6645352591003757e-15,"maxTau":4.3642867098014904e-13,"maxHeight":1.3779667511204519e-14,"tilted":49005,"upright":58802,"vertical":39204}`.

- `node verify_central_orbit.mjs` — section 6: physical existence, ballistic return, central Jacobians by centered finite differences (step 1e-6 min(d,2-d)), determinant and full return trace, figure 5 Bezier controls rounded to 10 decimals. Function executed in JavaScript tool environment; standalone Node process not run. Result: `{"tested":20,"invalid":1,"maxOrbit":2.6645352591003757e-15,"maxJac":9.798001077143681e-9,"maxDet":2.220446049250313e-16,"maxReturnTrace":2.6570243782941816e-9,"maxBezier":4.726341540362e-11}`.
