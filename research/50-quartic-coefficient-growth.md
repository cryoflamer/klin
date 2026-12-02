# 50. Зростання формальних компенсаторів до порядку 20

2026-12-02. Продовження 49, Issue #2. FORMAL, NUMERICAL: багаторозрядна рекурсія для коефіцієнтів і формальних власних векторів. CONJECTURE: різна асимптотика класичного та квантового секторів; Gevrey-1 як робоча гіпотеза. OPEN: збіжність, Borel summability, точний нескінченновимірний спектр. Рукопис не змінено.

## Алгоритм

Конвенції 49. Переносимо правий множник ліворуч від D, як у third.py. Позначимо E=exp(iL(X)), R=exp(iB), D після ділення на незбурене власне число. Для фіксованого n використовуємо ненормований базис |n+2k> з ladder-коефіцієнтами: X² переводить компоненту k у k+1 з коефіцієнтом 1/2, k з (2(n+2k)+1)/2, k−1 з (n+2k)(n+2k−1)/2. Заборонені негативні рівні не додаються. D діє як z^(2k), z=(3−4i)/5; перенесений правий профіль має спряження z^k зліва і z^(−k) справа.

Фіксуємо λ(b)=exp(−ib n(n+1)), v_0=e_0, (v_r)_0=0 при r>0. W=RDv. Коефіцієнти exp(iL) отримуємо через E_r=(i/r)Σ_{a=1}^r a P_a E_{r−a}, поліноми від x². На порядку r спочатку P_r=0 (крім фіксованого r=1). Обчислюємо w*_r=Σ_{k=1}^r R_k D v_{r−k}; t_r=w*_r+Σ_{k=1}^r E_k W_{r−k}−Σ_{k=1}^r λ_k v_{r−k}. Діагональ t_r/i дає залишкову фазу, бо попередні порядки вже узгоджені. Знаходимо дійсні c_{r,d} через систему моментів на перших floor((r+1)/2)+1 рівнях; для парного r кількість визначається довжиною списку d=r+1,r−1,...≥0. Далі t_r←t_r+iP_r(X)e_0, (v_r)_k=(t_r)_k/(1−z^(2k)) для k≠0, W_r=w*_r+Dv_r. Діагональний залишок перевіряється на всіх вибраних n, включно з невикористаними у fit. У точній арифметиці еквівалентність випливає з формального рівняння на власний вектор; існування поліноміального компенсатора — 49.

## Результати

mpmath 1.3.0; NumPy 2.3.5. Запуски growth(9,80), growth(20,110), growth(12,80). Для 20 порядків n=0..13, час 35.08 с у поточному середовищі. Максимальна діагональна нев'язка r=20: 9.1711e−60 (абсолютна, не спектральна оцінка). Перевірка до r=12 при 80 знаках: max |c80−c110|/max(1,|c80|)=2.888018906258253e−63. P1–P5 збігаються з 49 за наведеними значущими цифрами. Малі чисельні константи на непарних порядках не є доказом їх точного занулення.

| r | старший A_r | max abs c |
|---:|---:|---:|
|4|1.30232696208066|13.0160239739651|
|5|3.07643896239120|382.975440756831|
|6|27.7202935359328|9165.44910503829|
|7|271.704406819263|969953.565185443|
|8|2591.13488405526|40471200.4267884|
|9|24145.6706598690|3134635385.30673|
|10|216278.467779512|255126313683.901|
|11|1909363.57957395|14246483492335.9|
|12|16278794.2349319|1814508502136507.85|
|13|136359650.966635|1.22517958031623126e17|
|14|1102086541.01072|1.57986887325129111e19|
|15|8697495954.75727|1.51407202600391372e21|
|16|65671444546.6625|1.68073814067572085e23|
|17|480061996932.459|2.12164842786598826e25|
|18|3183219396136.68|2.12315062563714602e27|
|19|22967302164403.3|3.39972277974738494e29|
|20|15588943500278.8|4.55404870084253427e31|

P6 coefficients in descending powers 14,10,6,2: 27.7202935359327709, 2747.92831932750563, 892.281608270744872, −9165.4491050382903. P7 in powers 16,12,8,4: 271.704406819263321, 34645.7047062855143, −210875.260093201016, −969953.56518544332. Constant approximately −2.59e−102.

## Growth and preliminary Pade diagnostics

Leading-degree sector is insensitive to lower Weyl degrees in the filtered classical normal form. L_top=x² F(bx²), F(t)=Σ A_r t^r. Ordinary diagonal Pade [6/6], [8/8], [10/10] show conjugate poles near 0.11536±0.01796i, 0.11589±0.01959i, 0.11328±0.02419i respectively. Not a certified convergence radius; r=20 A_r drops relative to r=19, suggesting oscillation or resonance structure rather than a stable positive ratio.

C_r=max |c| grows from 13.0 to 4.55e31. C_r^(1/r) at r=10,15,20: 13.83,25.82,38.28. For fixed x=1, |P_r(1)|^(1/r) = 13.67,24.44,36.16. Fit log C_r=α+βr+s log(r!) gives s=0.833 (r≥6), 0.934 (r≥10), 1.259 (r≥14). Only a finite-order indication, sensitive to window, not a proof of divergence or Gevrey order.

Borel transform B_x(t)=Σ P_r(x)t^r/r!; coefficients calculated at high precision, roots of rational approximants via double precision numpy.roots after variable scaling t=0.2u. At x=1 [8/8] poles 0.02629091416±0.15575402588i; [10/10] 0.02658840264±0.15529295310i. The smaller pair −0.02405963374±0.03790449875i in [10/10] is near numerator zeros (distance 1.4e−14). At x=0.5 [8/8], [10/10] positive poles 0.11884880597, 0.12011969706 have nearby numerator zeros (distance ~1e−9), so cannot be treated as genuine positive-axis singularities. Stable conjugate pair 0.01385327±0.16550881i and 0.01385379±0.16551337i also has nearby zeros (~4.7e−5), warrants further testing. At x=2 pole locations vary appreciably. No Laplace integration or verification of Borel summability performed. A finite rational approximation cannot establish analytic continuation, growth, or nonperturbative exact spectral equality. Next: study pole stability across more orders and x; exact or high-precision classical normal form separately; quantitative Gevrey bounds including small denominators.

## Reproduction

Run python research/scripts/50/growth.py (mpmath 1.3.0, NumPy 2.3.5). Script assembled from actually executed notebook functions and diagnostic snippets; the combined standalone file itself was not separately executed in this turn. Deterministic, no seed. No numerical diagonalization or changes to manuscript.
