# 61. Дробово-степеневий базис для неаналітичної частоти

2026-12-02. Продовження 60. NUMERICAL: адаптований дробовий базис поліпшує класичну нев'язку; квантова корекція зменшує похибку фаз, але великі нев'язки власних векторів при зміні DVR. OPEN: стійкість нескінченновимірного наближення, контроль екстраполяції, точна реалізація. Рукопис не змінено.

## Анзац

Незміщений дробовий закон 60, Ω=θ+T v^(1/3), Imax=160, T=.08. Біля центра частота неаналітична за I, тому базис 58 не адаптований до цієї залежності. Замість v у поправках косинусних амплітуд використовуємо z=v^(1/3): F_k=δ_(k,1)+z Σ a_jk T_j(2z−1), аналогічно G. Нормований kick: F t P(2t−1), t=(vF²)^(1/3), де P — поліном у базисі Чебишова. У масштабованій координаті X це K(X)=X|X|^(2/3) P(2|X|^(2/3)−1); leading nonzero term відповідає потенціалу |x|^(8/3), який є C², але не C³, якщо його коефіцієнт ненульовий. L(x)=3 Imax ∫₀^((x²/(2Imax))^(1/3)) t³ P(2t−1) dt. Диференціювання нормованого kick за F: t[(5/3)P+(4/3)t P'], де P' похідна за аргументом 2t−1. Формула на F=0 за неперервним продовженням.

## Класичні розрахунки

NumPy 2.3.5, SciPy 1.17.0, float64, OPENBLAS_NUM_THREADS=1. Ініціалізація 58, симетричний fit, потім асиметричний старт l0+=.02T,r0−=.02T; 24×max(96,8K+4) навчальна, 61×129 контрольна сітка. Параметри least_squares 58. Напрямна перевірка аналітичного Jacobian на симетричних розв'язках: RNG default_rng(42), нормований гаусівський напрям, центральна різниця h=1e-6.

|K,M,P|mode|status/nfev|RMS e|max e|max action defect|
|---|---|---|---:|---:|---:|
|7,8,8|sym|3/12|3.8774979091e-5|1.6397489855e-4|1.0603604395e-7|
|7,8,8|asym|0/100|2.9774231097e-5|1.4063984687e-4|4.0600459235e-6|
|12,8,8|sym|2/6|1.1790190221e-5|6.6604494405e-5|4.9852835193e-9|
|12,8,8|asym|0/100|1.0647705156e-5|6.7015600127e-5|1.4418786202e-6|

Jacobian relative directional errors 2.1734e-10,1.9772e-10 for K7,12 sym. Compared with 60 asym RMS 7.0778251490e-4, improvement factor 66.5, with both change of basis and resolution (at same K7 factor 23.8; training grids differ). Asym slightly better RMS than sym but worse action defect. No full map/canonical/orbit check here. Status 0 means evaluation limit, not certified optimum.

## Quantum

Reuse broad.py of 60, substituting fpot for polynomial pot, K12 profiles, M8 correction remains ordinary polynomial, training/holdout/continuation identical. For N256 tracked base max train/holdout/external: sym (.00522450358,.00459663318,.00439941137); asym (.00522499572,.00460808129,.00449801594). Thus the phase assignment is reasonable in these tests, unlike narrow polynomial-basis fractional test 60; cannot isolate contribution of basis and continuation by this comparison.

|mode|N|train max|holdout max|external max|max padded residual|min squared overlap|
|---|---:|---:|---:|---:|---:|---:|
|sym|256|2.6592713608e-4|1.0722675345e-4|3.9948333983e-3|—|—|
|sym|384|2.6595988649e-4|1.0720948712e-4|3.9947657563e-3|.00265885587|.9999824428|
|sym|512|2.6597203429e-4|1.0720316019e-4|3.9947566740e-3|.00314246994|.9999881124|
|asym|256|2.5826656165e-4|9.2528042137e-5|4.1260438155e-3|—|—|
|asym|384|2.5826732338e-4|9.2510921040e-5|4.1259995530e-3|.00747089331|.9998589998|
|asym|512|2.5826752098e-4|9.2504690017e-5|4.1259467477e-3|.00736902032|.9925971358|

Condition J train sym/asym 1604.54/2840.29; correction norm .03717069/.03205190. Corrected phase values stable to ~1e-7 across tested N, but eigenvector residuals are large and do not decrease monotonically. Therefore phase agreement is not enough to establish converged eigenstates. Nonanalytic profiles may induce slow oscillator-basis tails; this explanation remains a hypothesis until tails are measured. External error ~.004 rad, only slightly smaller than base. Not a successful high-precision quantum reproduction of the unshifted fractional law.

## Reproduction

In research/scripts/60 run OPENBLAS_NUM_THREADS=1 python fractional_basis.py, then python frac_quantum.py with same environment. Executed in /tmp/klin60; frac_quantum.py adds preservation of prior polynomial npz as done manually before actual run. No binary fit files committed. Next: study tailored bounded quantum corrections, basis tails and independent validation; for a claim of physical universality test actual oscillator spectra (e.g. numerical quartic Schrödinger eigenvalues) rather than just their asymptotic power laws.