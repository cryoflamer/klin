# 79. Фібоначчієві ланцюги та вкладений резонанс при фіксованому параметрі

2026-12-02. Продовження 77–78. NUMERICAL: сім пар періодичних орбіт одного lens chart, дії в 60-значній арифметиці, локальний дочірній ланцюг і внутрішні площі. Не доказ існування golden torus, критичної ренормалізації, фізичної допустимості всіх орбіт оптичної лінзи чи мінімального кванта дії.

## 1. Карта і вибір параметра

F_f,k у канонічних координатах P=f(X), Y (78), f=sin X, inverse=arcsin P, k=1.497 для ВСІХ остаточних експериментів. Параметр обрано за попереднім пошуком поблизу еліптичного 5-cycle із 78. Батьківська точка z≈(.74570416,−.64274621), tr DF⁵=−1.6385435585030068, local linear frequency magnitude .4028110065709223. Використано позитивну форму G=[[−J21,(J11−J22)/2],[(J11−J22)/2,J12]]/sqrt(1−(trJ/2)²), зі знаком для positive definite та det=1; C^T C=G, det C=1. Власний winding визначено за сумою principal argument consecutive displacements around chosen parent, включно з closing segment. Знак від'ємний для F⁵ у цьому chart. Для кандидатів 2/5,3/8,... шукаємо F^(5q)(z)=z, не змінюючи k. Корені пошукової сітки відбирали за нетривіальним періодом, просторовою локальністю та winding; початковий search не доводить повноту. Частина великих проб покидала regular chart; для швидких обертів поблизу половини оберту angle unwrap має aliasing, тому не використовуємо їх для висновку про rotation profile.

## 2. Сім фібоначчієвих пар

Детермінований Newton/root у chart C, grid seeds по радіусах та кутах (nested.py, deep.py, more.py). Перевірені winding magnitude p/q для F⁵. Для кожного циклу всі точки перевірено на примітивність (відстань першої точки до всіх інших), max |P|<.908 для перевірених пар. Підтверджено незалежною реалізацією mpmath (60 decimal digits), аналітичний Jacobian, Newton max25, остаточна norm residual <1e−49; фактичний max ≈2.50e−50. Не інтервальна сертифікація. Пізні пари q55,89 після high precision уточнення перевірено також float64 winding (−21,−34); max float64 closure residual серед них 5.52e−14. Початковий q89 search знаходив також майже вироджені корені іншого winding 35/89 і нестійкі 33/89; вони відкинуті. Не заявляти, що знайдено всі пари.

| p/q (abs) | F period | trace elliptic | trace hyperbolic | residue elliptic R=(2−tr)/4 | residue hyperbolic |
|---|---:|---:|---:|---:|---:|
|2/5|25|1.996415622857427|2.003282507980427|.000896094285643|−.000820626995107|
|3/8|40|.938250597805493|3.002612186609326|.265437350549|−.250653046652|
|5/13|65|1.933938938493284|2.066034119869174|.0165152653767|−.0165085299673|
|8/21|105|1.919238993115162|2.080878799083701|.0201902517212|−.0202196997709|
|13/34|170|1.994416793761440|2.005583926215505|.00139580155964|−.00139598155388|
|21/55|275|1.999554638809297|2.000445365866013|.000111340297676|−.000111341466503|
|34/89|445|1.999997544487871|2.000002455512270|6.13878032269e−7|−6.13878067613e−7|

These fractions converge to ω*=(3−√5)/2=φ^−2 (or negative in signed convention), not the rotation number of the central F⁵ linearized orbit. Fibonacci period ratios tend to φ by arithmetic; the existence of these particular pairs is numerical. These are neighboring rational chains in the same local annular region, NOT seven mutually nested island generations. They can be used in a Greene-type test of a candidate golden circle, but rotational ordering, annular twist, branch continuity, convergence of the periodic orbit sets and actual torus existence/criticality have not been proved. Decline of late residues is compatible with regularity, not evidence of a critical torus.

## 3. Action differences

For t_i=arcsin P_i+Y_i the exact discrete action 15/77 with Φ=1−cos t:
S=Σ [2Φ((t_i+t_(i+1))/2)−kΦ(t_i)]. Compute signed difference S_ell−S_hyp for paired cycles at same rotation and period. Independent 60-digit sums in precision.py:
|period|ΔS|
|---:|---:|
|25|1.41421161661255247e−8|
|40|8.5268146463728133e−7|
|65|1.56173059885656768e−8|
|105|4.1597070097969935e−9|
|170|7.08625638550384203e−11|
|275|1.31605922489025991e−12|
|445|1.72269309418289149e−15|
These are differences of exact discrete orbit actions evaluated numerically, not certified errors at indicated digit count. Float64 direct subtraction would not reliably resolve the final value. Nonmonotonic first steps and strongly varying ratios; no universal constant area/action ratio inferred. This is not yet transport flux: minimizing/minimax characterization and appropriate partial barrier have not been established. Even a small action gap of a pair cannot be identified with a quantum of action without an independent criterion.

## 4. Truly local daughter chain around period 40

At same k, F⁴⁰ around the elliptic cycle has linear frequency magnitude ≈.1723. Found elliptic and hyperbolic six-point chains of F⁴⁰, primitive period 240 of F, winding +1 about chosen period-40 point. High precision traces 1.9826887360977633256 and 2.0162648661514774216, ΔS=S_ell−S_hyp=−3.63243058974732063e−10. Min separation from another point in full cycle .0002133002 or larger. Local radii in normalized chart .0003599277–.0004618269 for elliptic chain. Other candidate 7- and 13-point chains found numerically (periods 280,520); not high precision confirmed or used in final conclusions.

Geometric containment: initial point around period-40 center z+C^−1(.00045,0), 16384 iterations of F⁴⁰, star-shaped polygon by sorted angle, area 8.149059828938856e−7, max angle gap .00135304 rad; all six elliptic child points lie inside sampled radial interpolation, max r_child/r_curve=.8227455914. For .0005 corresponding values 1.0435647640436884e−6, .000906386, .7456001259. This is numerical evidence of local nesting, not a certified invariant boundary. Attempt to find an enclosing regular F⁵ curve around period-40 chain (more.py, radii .008,.01,.012,.014,.016, four axes, 8192 steps) did not succeed; best interpolation ratio 1.04928 with very large gap .7603, not evidence for containment. Therefore do not claim a proven three-level nested torus. F⁵→F⁴⁰ is a local satellite chain by winding; F⁴⁰→F²⁴⁰ additionally has numerically sampled surrounding curve.

## 5. Canonical inner areas

For each elliptic point take nearest point of paired hyperbolic cycle in its positive quadratic metric; v=z_hyp−z_ell. Initial z_ell+s v, s=.02,.05,.1. Estimate area from angle-sorted samples of F^n (16384 points, half-length control), normalization det C=1. These are selected inner-curve areas, not full resonance island areas and protocol not invariant under arbitrary nonlinear canonical conjugacy. Max half/full relative discrepancy 3.66e−5, max angular gap .00575 rad for these area tests. No proof of invariant curve or no longer term drift.
|period|S(.02)|S(.05)|S(.1)|
|---:|---:|---:|---:|
|25|3.062925148e−9|1.843064859e−8|6.928091630e−8|
|40|1.739133916e−8|1.024965471e−7|3.805119325e−7|
|65|5.879780045e−10|3.556659866e−9|1.349967797e−8|
|105|1.073831981e−10|6.684801896e−10|2.651499176e−9|
|170|3.046501282e−11|1.761488906e−10|6.206788620e−10|
|240|2.114214552e−11|1.300121684e−10|5.061090778e−10|
Ratio S_240/S_40 for s=.02,.05,.1: .00121567,.00126845,.00133007. Only a single local transition and chosen protocol, not a universal area constant. No areas measured for periods 275/445: high period and small rotation angle require more sampling and accuracy. The Fibonacci siblings have nonmonotonic areas; previous 78 period doubling ratio ≈.0152 is a different mechanism. Neither demonstrates a nonzero minimal action.

## 6. Literature and next work

MacKay, A renormalization approach to invariant circles in area-preserving maps, Physica D 7 (1983), DOI 10.1016/0167-2789(83)90131-8; Meiss and Sander, Birkhoff Averages and Rotational Invariant Circles for Area-Preserving Maps, arXiv:2001.00086 (bibliographic abstract checked); Alus, Fishman, Meiss, Statistics of the Island-Around-Island Hierarchy in Hamiltonian Phase Space, PRE 90,062923 (2014), DOI 10.1103/PhysRevE.90.062923. Meiss, Symplectic maps, variational principles, and transport, Rev. Mod. Phys. 64,795 (1992), DOI 10.1103/RevModPhys.64.795. Search abstracts/snippets reviewed, not a full literature audit. General golden-mean/Greene and action-flux methods are known. Do not claim novelty of Fibonacci sequences or known renormalization laws. Next: test candidate golden circle via actual rotational ordering / invariant circle parametrization and Birkhoff averages; determine critical k for that circle before measuring critical scaling; compare with other f and other metallic means. For genuine flux establish minimizing/minimax structure. No physical branch audit of lens/wedge geometry, no modification of manuscript.

## 7. Reproducibility

Local executed files /tmp/klin79/{probe,nested,deep,fixed,more,precision}.py, saved research/scripts/79; probe imports already saved scripts/78/{scan,cascade}.py via added relative path. Other small changes only comments/whitespace. NumPy 2.3.5, SciPy 1.17.0, Numba 0.65.1, mpmath 1.3.0. Run OPENBLAS_NUM_THREADS=1 python research/scripts/79/{file}.py individually; precision.py independent of other scripts. No random seeds. Initial wedge searches and lens at nearby k used only for choosing example, not part of fixed-k comparison. All result statements above distinguish sampling, numerical closure and topology.
