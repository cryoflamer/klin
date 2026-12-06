# MAG — стан дослідження

Track: MAG
Workflow: active
Issue: #10
Next ID: MAG-005
Source revision: 74ff88346dd4134899d989676f0471c873344949

## Goal
Точне аналітичне CHM критичної золотої магнітної лінзи R=D=1, rho=sqrt(3)/2. Спочатку скінченна задача #10 — борелівське рівняння комплексної гілки, а не безкінечне нарощування джетів. Глобальне спряження й інші геометрії не випливають із локального результату.

## Proven
Зафіксовані доведення: [250-magnetic-formal-conjugacy.md](https://github.com/cryoflamer/klin/blob/74ff88346dd4134899d989676f0471c873344949/research/250-magnetic-formal-conjugacy.md) — формальна теорема; [253-magnetic-stable-internal-inverse.md](https://github.com/cryoflamer/klin/blob/74ff88346dd4134899d989676f0471c873344949/research/253-magnetic-stable-internal-inverse.md) — стійке внутрішнє обернення з поправкою нормування у 257; [254-magnetic-characteristic-period.md](https://github.com/cryoflamer/klin/blob/74ff88346dd4134899d989676f0471c873344949/research/254-magnetic-characteristic-period.md) — характеристичний період, аналітична лінійна задача; [255-magnetic-action-variation.md](https://github.com/cryoflamer/klin/blob/74ff88346dd4134899d989676f0471c873344949/research/255-magnetic-action-variation.md) — точна дискретна варіація; [256-magnetic-discrete-cohomology.md](https://github.com/cryoflamer/klin/blob/74ff88346dd4134899d989676f0471c873344949/research/256-magnetic-discrete-cohomology.md) — модельний контрприклад аналітичній дискретній розв'язності, не доказ розбіжності фізичного CHM. [263-magnetic-gevrey-summability.md](https://github.com/cryoflamer/klin/blob/74ff88346dd4134899d989676f0471c873344949/research/263-magnetic-gevrey-summability.md) — застосування теореми López-Hernanz: Gevrey 1/4 і 4-сумовність формальної комплексної кривої поза можливими особливими напрямками, два класи склеювання. Ці наукові статуси перенесені з нотаток, а не повторно доведені в #15.

## Formal
[250-magnetic-formal-conjugacy.md](https://github.com/cryoflamer/klin/blob/74ff88346dd4134899d989676f0471c873344949/research/250-magnetic-formal-conjugacy.md): існування формального спряження в усіх порядках; не аналітична збіжність. [257-magnetic-complex-separatrices.md](https://github.com/cryoflamer/klin/blob/74ff88346dd4134899d989676f0471c873344949/research/257-magnetic-complex-separatrices.md): формальні гілки та індекс, правильний масштабований H6=X²Y²(X²+Y²)/16 (а не /8); відповідні внутрішні P з 252 подвоюються, осьові поправки не змінюються.

## Numerical
[249-magnetic-degree15.md](https://github.com/cryoflamer/klin/blob/74ff88346dd4134899d989676f0471c873344949/research/249-magnetic-degree15.md): канонічний джет до 15. [259-magnetic-sectorial-curves.md](https://github.com/cryoflamer/klin/blob/74ff88346dd4134899d989676f0471c873344949/research/259-magnetic-sectorial-curves.md): кінцеві крайові наближення, Stokes splitting не розрізнено від похибки. [263-magnetic-gevrey-summability.md](https://github.com/cryoflamer/klin/blob/74ff88346dd4134899d989676f0471c873344949/research/263-magnetic-gevrey-summability.md): гілка до 128, 384/512 біт, максимальна відносна розбіжність 7.90e-14; не інтервальне підтвердження. Нестійкі полюси Паде не є знайденими борелівськими особливостями.

## Open
Збіжність комплексної гілки й повного CHM — окремі проблеми; справжні стрибки Стокса не виміряно. Немає доведеної точності аналітичного спряження.

## Checkpoint
Прийнятий чисельний масив 263, ревізія 74ff88346dd4134899d989676f0471c873344949. [manifest.json](https://github.com/cryoflamer/klin/blob/74ff88346dd4134899d989676f0471c873344949/research/checkpoints/263/manifest.json), [graph-128-512.b64](https://github.com/cryoflamer/klin/blob/74ff88346dd4134899d989676f0471c873344949/research/checkpoints/263/graph-128-512.b64); [263-magnetic-borel.py](https://github.com/cryoflamer/klin/blob/74ff88346dd4134899d989676f0471c873344949/research/scripts/263-magnetic-borel.py) і [263-magnetic-graph-fixed.py](https://github.com/cryoflamer/klin/blob/74ff88346dd4134899d989676f0471c873344949/research/scripts/263-magnetic-graph-fixed.py). Маніфест задає 129 signed 65-byte big-endian integers, zlib/base64, 512 fractional bits, x=t/8; не точні раціональні коефіцієнти. Відновлення з кореня: python research/scripts/263-magnetic-borel.py. #15 перевіряє наявність і Git blob, але не повторює декодування/завантаження; це окремий тест #19 до наступного дорогого етапу. Не дублювати масив.

## Next
[#10](https://github.com/cryoflamer/klin/issues/10) — вивести рівняння для 4-борелівського образу точного графового рівняння або чотирьох компонент mod 4, перевірити на збереженій точці 263, виділити лінійний оператор та нелінійні згортки; зафіксувати контрольоване продовження або конкретну перешкоду. Не вимагати розв'язання всього CHM для закриття етапу. Наступний новий запис MAG-005 (MAG-001–004 — окрема інваріантна гілка, не виконання #10). Не починати тут науковий етап в межах #15.

Окрема відкладена гілка [#50](https://github.com/cryoflamer/klin/issues/50): [MAG-001](notes/MAG-001-invariant-coordinate-route.md), інваріантні канонічні координати, квадратура та класифікація калібровок. Після аудиту 210,211,232,243–246 починати зі змішаного інваріанта q=vH(v,w²) та регуляризованого внутрішнього рівняння 246; не повторювати доведені радіальні й фіксовані висотні перешкоди. Не активувати автоматично; #10, прийнята чисельна точка 263 і статус #9 незмінні.

За окремим запитом автора виконано обмежений геометричний тест #50: [MAG-002](notes/MAG-002-vertex-boundary-invariants.md), коміт cf13c3c841e661cb61dec533a4c4a82f4d4fb178. Степені вершин генерують аналітичні інваріанти I_A, але як пара вироджуються на центральній орбіті; конкретний симетризований мультиплікативний анзац не проходить осьову умову 246. Наступний геометричний тест — інша змішана функція, узгоджена з точною парною частиною 1/f'. Статус основного етапу #10 та його checkpoint незмінні.

[MAG-003](notes/MAG-003-distance-functional-equation.md), коміт bf86db7b764056288f780cdddb643a9ad9343785: точне скалярне функціонально-диференціальне рівняння в геометричних координатах u,v, L(u,v) D_Q=L(0,z)b'(z), b(z)=Q(u,v)+Q(v,u), Q=uH(u,w²), H(0,w²)=1. Необхідність і достатність для заданих інволюцій та нормування 246; p,f реконструюються квадратурою та осьовим обмеженням. Геометрія перевірена символічно та на 441 стані. Аналітична розв'язність відкрита. Наступний окремий крок #50 — дослідити аналітичну розв'язність цього рівняння, не повторювати формальну теорему. #10, #9 і checkpoint 263 незмінні.

[MAG-004](notes/MAG-004-mixed-function-integral-reduction.md), коміт fd82dd2195a7ff17e4c9680f836f458dd45eef43: точне граничне рівняння для G при Q=b(u)+u²v²G, симетричний регуляризований залишок E/(u²v²), інтегральна редукція до однієї симетричної функції σ(z,t)=σ(z,−t) з b, Q через квадратуру. Аналітична розв'язність відкрита; анзац σ=z виключено через порушення інволютивної умови. Символічні перевірки виконано. Наступний можливий обмежений крок #50 — лінеаризація інтегрального рівняння при σ=z+(z²−t²)H(z,t²), перевірка можливості оцінок в аналітичних нормах, не новий довільний підбір джетів. #10, #9 та checkpoint 263 незмінні.

## Dependencies
CODE: функціональна форма CHM, Research 03, 260; GEO: фізична геометрія; SEP: комплексна динаміка. Відкладений #9 не поновлювати автоматично. Старий осьовий odd-code obstruction 222 стосується конкретного коду, не всієї теореми 250.
