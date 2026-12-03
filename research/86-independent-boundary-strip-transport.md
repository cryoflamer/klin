# 86. Незалежні смуги вздовж транспортного бар'єра: перевірка однопараметричного масштабування

2026-12-03. Продовження 85. NUMERICAL: близький collapse matched-lobe transfer не зберігається для окремо побудованих локальних смуг. PROVEN: площа задає trace та upper bounds, але не overlap/dynamical matrix elements. OPEN: транспорт між цілими хаотичними областями, довгочасний crossover, критична ірраціональна границя, фізична квантова лінза.

## 1. Постановка та геометричний контроль

Ті самі раціональні D, G=F^5, k=1.4975, n=275,1885, m513 з 83–85. Використано largest outgoing lobe L_out лише для визначення положення та tangential scale експерименту: centroids c_o, c_i=G^-1(c_o), ширини s_i,s_o у t=asin P+Y рівні половині t-span L_in,L_out. Це НЕ цілком незалежна глобальна постановка: центри і tangential spans все ще пов'язані з класичними лобами. Але фактичні input/output regions не є образами одна одної. Для кожного центра незалежно перетинаємо canonical polygon D горизонталлю t=t_c, беремо найближчий кінець інтервалу внутрішності товщиною >4 Phi/s, вибираємо прилеглу монотонну гілку P=b(t). Лінійна інтерполяція перетворених polygon vertices, перевірка повного t-span. Смуги визначено без quantum fit: t∈[t_c−s/2,t_c+s/2], P=b(t)+sign*(Phi/s)*u, u∈[0,1]. Для input знак у бік внутрішності D, для output назовні. Площа Phi за construction. Два output controls: та сама смуга у бік внутрішності, та зовнішня при u∈[2,3]. Всі три мають однакову площу; ширина та polynomial fit rule однакові. Когерентні POVM frames як 84 (separate cubic shear/squeeze fit of each strip, не одна фіксована фізична Gaussian POVM для всієї карти). Усі три детектори порівнюються з тією самою еволюцією input mixture.

Початкова спроба з повним t-span n275 не пройшла monotone graph assertion; вирішено застосувати половину t-span для обох. Початкова спроба найближчої до c_i гілки n1885 дала лише .6293 input area inside D, а для quarter span .4993. Відкинуто. Причина: кілька близьких перетинів boundary, вузький внутрішній прошарок товщиною ~1.1e−7–2.2e−7 та проміжок до основної області ~2.5e−7 у вхідному околі. Вибір ширшого інтервалу як вище дає коректніший контроль. Ця геометрична зміна не є optimization of quantum transmission. Важливо: n275 input має ~.9973 area inside D, не 100%; решта ~.0027 через складну boundary geometry/interpolation; не називати ідеально внутрішнім станом. n1885 input membership 1.0 за quadrature; усі out/far 0, inside controls 1.0. Це sampling checks, не сертифікована належність усіх точок.

|n|Phi|s_i|s_o|inside input (order48)|
|---:|---:|---:|---:|---:|
|275|4.495211524578032e−9|.0006668044142653651|.002034736306612772|.9972563828|
|1885|2.089395691586756e−10|.000797728136803344|.0011473980724636679|1.0|

Класичний контроль: рівномірна міра input strip, forward exact G на tensor Gauss grid 128² і 256²; перевірка попадання у визначені смуги за t-span і u. Це НЕ probability of leaving whole D. Оцінки 256²:
|n|out|inside control|far control|
|---:|---:|---:|---:|
|275|.6568427995|.2753376975|0|
|1885|0|.9720704875|0|
128²: n275 .6568093048,.2754723452,0; n1885 0,.9720255250,0. Zeros mean no sampled hits, not analytic zero proof. For n1885 independent broad-region strip does not select actual classical escape lobe. Different placement/overlap, not solely a different detector. Sample geometry itself shows why normalizing by total barrier flux cannot determine every local transfer.

## 2. Quantum results

Adaptive nonlinear metaplectic method 85, exactly same five-step U (within numerical phase evaluation), common scalar phase omitted. Tensor Gauss input/output quadrature on independent strips. Effects from frame() in 84, retain eigenmodes >1e−10, compute p_mix=tr(A_o U A_i U†)/tr A_i and s1² of T. Commands (actually executed):
OPENBLAS_NUM_THREADS=1 python research/scripts/86/independent.py 275 32768 40 48 48 .3 1 3 10
OPENBLAS_NUM_THREADS=1 python research/scripts/86/independent.py 1885 65536 40 48 48 .3 1 3 10
Columns after period: FFT N, normalized L, Fock cutoff, quadrature order, r=2πh/Phi. Versions NumPy 2.3.5, SciPy 1.17.0, Shapely 2.1.2. Deterministic. Max Gram error 2e−15, recorded tails <1.8e−7 across main runs, trace errors <1.1e−10 vs 1/r; center closure <4.5e−15. Not rigorous FFT/geometry errors.

|n|r|p_mix out|p_mix inside|p_mix far|s1² out|
|---:|---:|---:|---:|---:|---:|
|275|.3|.5352280695|.2437499432|3.1588541e−6|.8412979664|
|275|1|.3910106660|.2125994752|.0006589612|.3337846723|
|275|3|.2166620335|.1406223511|.0088831588|.0706225054|
|275|10|.0768608066|.0568336738|.0338598877|.0076751347|
|1885|.3|.0742787370|.6778363617|1.3335e−15|.1708507141|
|1885|1|.1121482048|.4637375980|4.2362365e−7|.0989507954|
|1885|3|.1275496697|.2358660252|.0003005895|.0410810858|
|1885|10|.0723812798|.0731287915|.0153792033|.0072264911|

Tiny values (esp 1.33e−15) not resolved as physical nonzero quantities. r=1 controls with N65536 L48 nf56 order64 (275), N131072 L48 nf56 order64 (1885): p_mix out/inside/far respectively .3910094683/.2125964130/.0006592560 and .1120972917/.4637539112/4.1819735e−7. Max absolute change 5.1e−5; quadrature of piecewise linear boundary graph dominates uncertainty, not claimed convergence to exact D at m→∞. n275 input membership .9973645914 in control. No per-r independent grid control except r1. Code stored in scripts/86/geometry.py and independent.py (actual source with relative import paths adjusted). Output probabilities represent separate positive effects; not a joint partition or sum to one. Coherent tails and different POVM frames mean a positive quantum result for zero sampled classical transfer is NOT proof of tunneling.

## 3. Interpretation and rigorous limitation

At r=1 the difference between n275 and n1885 was .01953 for matched lobes (85), now ~.279. The two chosen independent-strip curves can even have different qualitative behavior; n1885 outside detection rises for r=.3→3 while inside falls. At r10 both outside probabilities closer (.07686,.07238) but this does not recover universal dynamics; small POVM traces already impose strong capacity constraints. Controls discriminate geometry: n1885 mainly interior classically and quantum-mechanically at smaller r, even though full rational barrier has nonzero flux; n275 mainly exterior for chosen source strip. Changing source and detector together in this test is deliberate, so cannot attribute all differences to detector choice alone.

PROVEN elementary obstruction to a general area-only equality for arbitrary local preparations/detectors: even U=I, fixed standard coherent frame, equal bounded window areas A, one has
$$p_{\rm mix}=\frac1{2\pi\hbar A}\int_{L_i}\int_{L_o}\exp[-|z-z'|^2/(2\hbar)]\,dz'\,dz.$$
Translate L_o arbitrarily far with fixed area; exponential bound by minimal separation makes p_mix→0, whereas overlapping windows have strictly positive probability. This is a measurement example, NOT a dynamical counterexample for a given isolated partial barrier. The rigorous upper bounds from 84 and trace identity from 83 survive. Need additional invariants: classical overlap Area(G L_i∩L_o)/A_i, geometry of windows and chosen POVM, and eventually phases/long-time recurrence; no derived closed multiparameter universal law yet.

Michler et al., PRL 109 234101 (2012), DOI 10.1103/PhysRevLett.109.234101, arXiv:1206.3118: checked publisher and arXiv abstracts; isolated partial barrier between chaotic regions, not arbitrary local strip detectors. Present negative result does not refute that long-time localization scaling. Next: distinguish whole-region classical transport from smearing by choosing a single common POVM, independent macroscopic inside/outside regions and controlled initial ensemble, and estimate the full transfer over times comparable to S/Phi. At small flux global simulation remains difficult. No proof of a minimal or unique intrinsic action; no manuscript changes.
