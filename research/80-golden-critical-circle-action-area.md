# 80. Кандидат на критичну золоту криву і двоїстість площі та дії

2026-12-02. Продовження 77–79. PROVEN (умовно щодо існування гладкої сім'ї інваріантних кривих): тотожність похідної середньої дії та канонічної площі. NUMERICAL: Fourier-колокація золотої кривої, Greene threshold estimates, періодичні орбіти до 3050, три оцінки характерної площі та action gaps. OPEN: справжня критичність, універсальне критичне масштабування, незалежний фізичний критерій квантування. Не виведення фундаментальної ℏ.

## 1. Реконструкція кривої

Карта F_f,k як 78–79, f=sin, P=f(X), Y, ω_can=dP∧dY. G=F^5, signed frequency ν=−(3−√5)/2, параметр θ∈R/Z. Рівняння G(Z(θ))=Z(θ+ν). Початкова апроксимація з q89, p34, період 445 (79), впорядкування phase index (−p j) mod q. Fourier interpolation, непарна кількість вузлів N. Newton з аналітичним Jacobian G, Fourier shift matrix, фазовою умовою ⟨Z−Z_ref,tangent_ref⟩=0 і допоміжною невідомою λ у напрямі повернутої нормованої дотичної. Розв'язуємо collocation equation з λ, контролюємо власне рівняння без λ між вузлами (8N зсунуті тестові точки, max component error). Незалежне від дискретних орбіт рівняння, але 445-cycle служить seed. Не rigorous a posteriori KAM proof. Площа A=∫_0^1 P Y_θ dθ обчислюється через Fourier derivative.

|k|N|off-grid defect|area|
|---:|---:|---:|---:|
|1.497|89|8.5643744e−9|.0002164474303469253|
|1.497|129|2.5355396e−10|.0002164474303616906|
|1.497|257|4.9293902e−14|.0002164474303616655|
|1.497|513|1.0536017e−13|.0002164474303616245|
|1.4974|513|4.6413454e−9|.0002680538139640104|
|1.4974|1025|4.7922777e−12|.000268053814104029|
|1.49745|1025|1.6276898e−8|.0002741854204006285|
|1.49746|513|поблизу критичної області точність деградує|—|
|1.49746|1025|1.3164288e−7|.0002754008913915468|
|1.49746|2049|3.4680139e−8|.0002754011086084264|

Для 2049 при k=1.49746 λ=−1.2386943e−11, collocation residual 7.13e−15 (сама колокаційна нев'язка оманлива; off-grid більша). Для 257 при k=1.497 λ≈1.55e−15. Погіршення Fourier convergence сумісне з наближенням до руйнування, не доказ відсутності кривої. При k=1.4974 N2049 off-grid defect 9.32e−12 (roundoff/conditioning, не монотонне покращення). Площа оцінена за апроксимацією, не сертифікована площа точної критичної кривої.

## 2. Greene threshold

Використано reversors I1(P,t)=(k sin t−P,t), I2(P,Y)=(P,−Y), F=I2 I1, t=arcsin P+Y. Для непарного n=2m+1 старт z∈Fix I2 (Y=0) і F^m z∈Fix I1, звідки F^n z=z. Для парного n=2m старт і F^m z на тому самому Fix Ij. Це знижує пошук до скалярного рівняння, avoids near-parabolic ill-conditioning of full shooting. Аналітична похідна через монодромію. Високоточні mpmath 42 decimal digits, Newton max25/30; перевірено повне повернення. Для 64 odd cycles (4 periods × 8 k × 2) max closure residual ~2.04e−32. Для n720 і 3050 при k=1.49746 max closure residual 1.59e−34. Примітивність і правильний winding −p у локальному нормованому chart батьківської орбіти перевірено незалежно float64; простий winding без нормалізації у сильно витягнутих координатах aliasing (виявлено в dual_orbit.py). 1885 і 3050 — нові довгі орбіти, не припущення.

|p/q|n=5q|k при R_ell-branch=1/4|
|---|---:|---:|
|21/55|275|1.497451937211407|
|34/89|445|1.497464377857318|
|55/144|720|1.497459769225789|
|89/233|1165|1.497461515239548|
|144/377|1885|1.497460866648005|

Це finite-period Greene threshold estimates, НЕ строгі межі kcrit; останні дві різняться 6.49e−7. Кандидат kcrit≈1.497461. Для n3050 direct threshold bracket continuation failed (Newton seed branch jump); не заявляти знайдений поріг для нього.

|k|R_275|R_445|R_1165|R_1885|
|---:|---:|---:|---:|---:|
|1.4974|.1123824|.04964418|.004300275|.0003714318|
|1.49745|.24272996|.17483215|.11724666|.07827182|
|1.49746|.28260177|.22424975|.22629766|.22785886|
|1.49747|.32882093|.28738207|.43669430|.66558559|
|1.49748|.38236778|.36797374|.84292896|1.95457944|
|1.4975|.51612181|.60182037|3.14769291|17.16560741|

Знак і тип стійкості можуть змінюватися після flip, тому R_ell-branch означає гілку, а не завжди еліптичну орбіту. Для 720 при 1.49746 R=.2523404106854641 та −.2576891763688832, для 3050 .2059615151424132 та −.2096495428692471. Контроль Greene criterion: https://arxiv.org/abs/1205.6143 (threshold ~.25 for golden twist-map studies); https://doi.org/10.1088/0951-7715/19/8/008 (obstruction and renormalization); reviewed search excerpts, not proof of twist/renormalization class here. Annular twist, global ordering, continuation of limiting torus not proved.

## 3. Незалежний прояв площі: похідна середньої дії

PROVEN identity for smooth differentiable family Z(θ;ν) of oriented invariant curves of G=F^5 at fixed k, θ∈R/Z, G Z(θ)=Z(θ+ν). Signed ν, not magnitude. Define t_j=arcsin P_j+Y_j, (P_j,Y_j)=F^j Z, j=0,…,5. Exact one-step generating action L(t,t')=2Φ((t+t')/2)−kΦ(t), Φ'=f. Then ∂_t L=−P, ∂_{t'}L=P', as t'=2X'−t and P'=k f(t)−P. Set
$$\mathcal B(\nu)=\int_0^1\sum_{j=0}^4 L(t_j,t_{j+1})\,d\theta.$$
Derivative telescopes to ∫[P5 ∂ν t5−P0 ∂ν t0]dθ. Since t5(θ;ν)=t0(θ+ν;ν), the chain rule adds ∂θ t0 at shifted phase. Cancellation of terms by periodic integration leaves
$$\frac{d\mathcal B}{d\nu}=\int_0^1P_0\,\partial_\theta t_0\,d\theta=\oint P\,dt=\oint P\,dY.$$
Last equality because P d(arcsin P) exact on regular inverse branch. For CCW simple curve (P,Y) this equals enclosed positive canonical area S; opposite orientation gives signed area. With ν in cycles per return no 2π factor. For rotation angle Ω=2πν derivative dB/dΩ=S/(2π)=J. This is structural generating-action identity, related to Mather β-function derivative in variational twist-map theory (see bibliographic source https://www.sciencedirect.com/science/article/pii/S0001870820304886). Our \mathcal B need not be minimal β; no minimizing assertion. Exact identity assumes differentiability; KAM sets can be Cantor sets so numerical finite differences are not proof of a smooth family.

NUMERICAL central finite difference from separately solved neighboring frequencies at fixed k=1.497, N513:
|h|[B(ν+h)−B(ν−h)]/(2h)|relative error vs Fourier area|
|---:|---:|---:|
|.0002|.00021644557965383449|−8.55e−6|
|.0001|.00021644696798772678|−2.14e−6|
|.00005|.0002164473167365344|−5.25e−7|
|.000025|.00021644740166859577|−1.33e−7|
Max neighboring off-grid defect 5.37e−13. At k=1.4974 some nearby frequency solves fail accuracy test (off-grid ~1e−6, derivative relative discrepancy .288 or .028). Do not use these failed estimates as confirmation. Use independent rational-action secants near critical instead.

## 4. Third measurement from rational orbit action secants

For n=5q periodic cycles, signed ν_q=−p/q, B_q=total discrete action/q (not /n). Polygon area computed by sorting the F^5 sample via phase index (−p j) mod q; shoelace, not full island area. Action values from mpcritical/dual_orbit (42 digits).

|k|period|polygon area|B_q|
|---:|---:|---:|---:|
|1.497|1165|.0002163522863574409|−.2359852241840810927201721|
|1.497|1885|.0002164724330617737|−.2359852217202815473315484|
|1.49746|1165|.0002753268329885135|−.2369521656232162866665649|
|1.49746|1885|.0002754203715492491|−.2369521624882581787139694|

Secant between these convergents: at 1.497 .0002164226158664821 (relative error vs Fourier area 1.15e−4), at 1.49746 .0002753778551606639 (relative difference vs N2049 Fourier area 8.44e−5). Average polygon areas .0002164123597096073 and .0002753736022688813. This is numerically independent measurement from orbits, not a theorem that the polygons converge to an actual critical curve. The near-critical common characteristic area is ~2.754e−4, action J=S/2π~4.383e−5 in this chart. It is neither smallest island area nor demonstrated physical ℏ_eff. Can set model ℏ_* equal to this J by convention, but the equality itself is not derived from classical mechanics; other rotation numbers select other areas. Need test whether a genuinely independent, dimensionless structural invariant selects the same scale in other phenomena.

## 5. Near-critical action gaps

At same fixed k=1.49746, ΔW=abs(S_ell−S_hyp) for paired cycles, not minimal area or certified transport flux:
|n|ΔW|ratio next/current|
|---:|---:|---:|
|275|2.60952056789863e−9|.19188876|
|445|5.00737670829952e−10|.25231349|
|720|1.26342866981769903e−10|.21056423|
|1165|2.66032889009999e−11|.23021739|
|1885|6.12453982528458e−12|.21035948|
|3050|1.28835503777606155e−12|—|

Late ratios roughly .21–.25, not constant; effective power q^(-s) gives fluctuating s≈2.86–3.43 from φ period scaling. No universality or true critical exponent inferred; k may not be exactly critical, low-period corrections, branch issues. These action gaps are already many orders smaller than enclosed area, ruling out identifying that area with an absolute lower bound for *all* classical action differences. Compare future critical rotation classes and action-scale observables; transport interpretation only after variational extremal characterization.

## 6. Reproducibility and limitations

Executed local /tmp/klin80 scripts on NumPy/SciPy/Numba from existing research79 runtime and mpmath 1.3.0 (42 digits), deterministic. Saved equivalent scripts in research/scripts/80, imports adjusted to relative 79 path. Run with OPENBLAS_NUM_THREADS=1: curve.py (writes /tmp/klin80/*.npy), area_dual.py, refine.py; mpcritical.py > critical.out; checkwind.py critical.out; threshold.py, dual_orbit.py, even.py, evencheck.py. mpcritical uses precise independent iterate from 79. Initial float64 continuation diagnostics not preserved (superseded by mp shooting). Initial raw winding diagnostic misleading near half-turn, fixed by normalized chart. Fourier high-N solve and q3050 threshold continuation have numerical limitations as above. No physical lens branch audit or manuscript change. Source priority not established; identity follows directly from standard generating-action mechanics, Greene criterion known.
