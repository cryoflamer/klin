# 81. Квантова перевірка кандидата на внутрішній масштаб дії

2026-12-02. Продовження 77–80. NUMERICAL: не виявлено особливої спектральної межі при ℏ=J_gold у досліджених локальних спектральних мірах; порівняння двох k, контроль продовження. FORMAL+VERIFIED: локальний кубічний jet дає незалежний провідний дефект повернення. Не глобальний спектр фізичної лінзи; не доказ відсутності всіх можливих спектральних проявів.

## 1. Оператор і протокол

F=I_B I_A, f=sin, A=k sin t, B=2 arcsin P, t=arcsin P+Y. У конвенції [P,t]=iℏ (63) U=exp(iV_B(P)/ℏ) Π exp(iV_A(t)/ℏ), V_A=k(1−cos t), V_B=2(P arcsin P+sqrt(1−P²)−1). Парні потенціали дозволяють перенести Π вправо. У P representation t=−iℏ∂_P. На finite periodic momentum lattice P_j=(j−N/2)ℏ, N=2 next_fast_len(ceil(box/ℏ)), t Fourier grid modulo 2π. Parity index −j mod N. За |P|>1 потенціал V_B продовжено лінійно зі slope π за |P|, alternative додає (|P|−1)². Це реальні продовження для unitarity; фізично не визначені, і periodic momentum wrap є чисельною глобалізацією. Фіксована нульова Bloch phase, не фізична гранична умова. Формули коректні в регулярному chart; не квантували next-wall selection або boundary diffraction.

Центр 5-cycle знайдено root з аналітичним Jacobian, max closure <1e−12. Лінійна позитивна квадратична форма G (det G=1), перетворена з (P,Y) до (P,t). Два normalized squeezed Hermite probes n=0,1: width sqrt(G22 ℏ), chirp −G12/G22, phase t0(P−P0)/ℏ. Gram error <1e−10. Це пробні стани, не точні eigenstates. Вимірюємо c_n(j)=<ψ_n,U^(5j)ψ_n>, середню return probability Rbar=T^−1 Σ|c_n(j)|². Spectral measure Fourier coefficients c_n(j); Fejér weights 1−|j|/(T+1), FFT 2T+1 nodes, normalized bin masses m_l≥0 (within roundoff), IPR=Σ m_l². IPR depends on resolution T, compare only same T; not number of exact eigenvalues. Norm error max 4.45e−13. Ні повний спектр, ні асимптотичні часи не обчислено.

## 2. Результат тесту

J*=.0002754011086084264/(2π)=4.383144776801899e−5 при k=1.49746; J0=.0002164474303616655/(2π)=3.444867846159786e−5 при k=1.497 (80). Ratio J0/J*=.7859352181091509. Sweep 16 h/J* for each k, T32, box1.25, ext0; обидва k при ТИХ САМИХ абсолютних ℏ. N from 19200 to 114688. Table: (Rbar0,Rbar1) and spectral IPR0,1 at k=1.49746.
|h/J*|Rbar0|Rbar1|IPR0|IPR1|
|---:|---:|---:|---:|---:|
|.5|.971668|.831902|.329679|.287821|
|.65|.955560|.646034|.324910|.248104|
|.8|.922579|.451962|.317302|.202468|
|.9|.882873|.348835|.309898|.180130|
|.95|.877150|.282147|.307689|.166594|
|1|.862242|.299587|.303515|.166808|
|1.05|.817950|.274835|.297214|.156128|
|1.1|.816751|.204666|.295770|.140931|
|1.2|.761922|.225521|.283682|.138952|
|1.35|.683111|.134830|.272049|.113080|
|1.5|.624481|.170527|.257401|.116280|
|1.75|.570354|.101877|.244534|.092213|
|2|.407796|.113018|.213535|.090993|
|2.25|.450924|.080965|.215698|.078091|
|2.5|.382912|.070569|.201367|.071658|
|3|.232002|.069713|.162474|.069600|

No special change at h/J*=1 in either observable. At k=1.497, same h grid, Rbar0 = .970910,.947428,.910363,.873195,.848402,.793297,.811777,.778757,.716558,.689792,.527646,.519140,.388720,.449135,.393005,.225610; Rbar1=.799392,.608982,.397199,.311907,.307994,.253103,.188350,.204846,.210024,.153774,.144268,.112715,.114650,.081591,.074872,.079902. IPR0=.329319,.323193,.314062,.306921,.301309,.294860,.294421,.287794,.278228,.268342,.245939,.235542,.212560,.214557,.199083,.163860; IPR1=.280913,.238849,.196498,.171501,.169428,.154024,.141526,.142131,.135714,.119938,.112167,.095931,.095075,.078091,.076137,.074131.

Cross-comparison on common domain of h/J ratios (exclude .5 from k=1.49746); linear interpolation of other k data in h/Jk. RMS difference between curves at same absolute h vs same h/Jk: Rbar0 .03828 vs .08849; Rbar1 .03423 vs .11022; IPR0 .005624 vs .019929; IPR1 .006975 vs .031055. Thus the golden-area normalization worsens collapse in this limited comparison; not statistical proof of general absence. Interpolated first Rbar=.5 crossings (arbitrary diagnostic, not spectral transition): k=1.49746, n0 h=8.14475e−5 (1.8582 J*), n1 h=3.34377e−5 (.76287 J*); k=1.497, n0 h=7.83132e−5 (2.2733 J0), n1 h=3.18737e−5 (.92525 J0). Conventional EBK for a simple contractible loop with Maslov index 2 gives J_n≈(n+.5)ℏ, so ℏ=J* is not generically a threshold even for a curve enclosing one Planck cell. EBK values 2J and 2J/3 not asserted valid in this low-n, nonintegrable regime.

Longer control T128: each k at own h/Jk=.8,1,1.2,2, 3 variants: base box1.25/ext0, enlarged box1.5/ext0, box1.25/ext1. Table base Rbar and range across variants:
|k|h/Jk|Rbar0 base|min-max|Rbar1 base|min-max|
|---:|---:|---:|---:|---:|---:|
|1.49746|.8|.854594|.851782–.857621|.195056|.195056–.203085|
|1.49746|1|.726192|.700270–.726192|.084904|.082903–.084904|
|1.49746|1.2|.505148|.505148–.515660|.064429|.064429–.067026|
|1.49746|2|.125041|.123636–.126124|.029751|.028957–.029751|
|1.497|.8|.927834|.927834–.931016|.327536|.303839–.327536|
|1.497|1|.836680|.836680–.839191|.135480|.135480–.139142|
|1.497|1.2|.669738|.663513–.673156|.074739|.074739–.075512|
|1.497|2|.200112|.194678–.200167|.034862|.034862–.036393|
No convergence claim in T, differences across extensions are real systematic uncertainty. At k=1.49746, h=J*, one-return e0=.18517808, e1=.40578955; no small quasimode residual. The test is for bare probes and their spectral measures, not optimized quasimodes or full spectral flow. No sharp universal threshold inferred.

## 3. Independent local nonlinear scale

Let L=D F^5 at the periodic point in canonical (P,t), C^T C=G with det C=1, R=C L C^-1 orthogonal symplectic. In local coordinates z=(q,p),
R^-1 C[F^5(z_*+C^-1 z)−z_*]=z+X_H3(z)+O(|z|³), H3=a q³+b q²p+c qp²+d p³, with X_H=(H_p,−H_q). Compute second derivative by analytic chain rule through five exact maps: p'=k sin t−p, t'=2 asin p'−t; symplectic compatibility of quadratic vector field checked numerically. 
|k|a|b|c|d|
|---:|---:|---:|---:|---:|
|1.49746|.1568955606|−1.7742338156|24.1274339862|8.8492575217|
|1.497|.1747272457|−1.8107813222|22.9945930544|7.9005262708|
FORMAL: because exact shear phases have Taylor cubic terms, after displacement and removal of linear metaplectic rotation, the leading operator perturbation on fixed Hermite states is −i√ℏ Weyl(H3) at ℏ=1 (phase convention irrelevant to variance). Thus e_n²=1−|c_n(1)|²=ℏ Var_n(H3^W)+o(ℏ). Not an all-order normal form or rigorous remainder. Weyl order via symmetric cubic products in n=0..11 basis (sufficient for n0,1 cubic moments). 
|k|Var0|Var1|1/Var0|1/Var1|
|---:|---:|---:|---:|---:|
|1.49746|667.93343077|3433.48107471|.00149716|.00029125|
|1.497|590.33430083|3006.54956734|.00169396|.00033261|
Numerical ratios e²/(ℏ Var):
|k|h|n0|n1|
|---:|---:|---:|---:|
|1.49746|1e−5|1.06690889|1.06934425|
|1.49746|5e−6|1.03651793|1.04106368|
|1.49746|2.5e−6|1.01909674|1.02236987|
|1.497|1e−5|1.05112587|1.05334996|
|1.497|5e−6|1.02763361|1.03105439|
|1.497|2.5e−6|1.01437572|1.01676067|
This is another action scale from local classical derivatives, state-dependent and much larger than J*. Inverse variance is a formal short-return scale only, NOT actual threshold where leading expansion would give unit defect. Depends on chosen linear probe family (nonlinear canonical dressing can change cubic jet). No fundamental ℏ extracted.

## 4. Interpretation and next work

A geometrically selected invariant circle action and short-time nonlinearity scales do not single out the same ℏ. A more directly dynamical comparison would be classical transport across a partial barrier of known turnstile flux Φ and quantum transfer probability vs Φ/(2πℏ). Literature: Michler, Bäcker, Ketzmerick, Stöckmann, Tomsovic, Universal Quantum Localizing Transition of a Partial Barrier in a Chaotic Sea, PRL 109,234101 (2012), DOI 10.1103/PhysRevLett.109.234101, arXiv:1206.3118 (abstract checked). Their result concerns flux, not enclosed area; our action gaps 80 not yet certified flux. Need establish barrier/variational branches, calculate flux and corresponding transport observable. Alternatively reconstruct nonlinear dressed probes, compare spectral flow for multiple states and Bloch phases. No novelty claim for known EBK or flux criterion. Do not reinterpret negative result as proof that no intrinsic classical action can ever be selected.

Reproducibility: executed /tmp/klin81/sweep.py, control.py, local.py, saved unchanged in research/scripts/81. NumPy 2.3.5, SciPy 1.17.0, float64, deterministic, OPENBLAS_NUM_THREADS=1 python script.py. 32 sweep cases T32, 24 control cases T128, six local one-return cases; largest lattice N=1000000. All completed. Raw outputs not committed separately; tables and code preserved. Manuscript unchanged.
