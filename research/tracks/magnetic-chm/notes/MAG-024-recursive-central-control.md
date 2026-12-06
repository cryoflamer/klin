# MAG-024. Послідовна центральна компенсація через b20 і b24

2026-12-06, #50, окремий скінченний крок за запитом автора. VERIFIED точне рекурсивне застосування MAG-022 при m=20,24, повна скалярна компенсація D=24,28, holdout D=26,30; порівняння трьох калібровок. OPEN збіжність і контроль росту між керованими порядками; незалежна композиція F^4 на нових D не виконувалась. Вихідний HEAD 4694b7465624fb4c77730b4c34c76d77107147e4. Джерела MAG-018–023. #9,#10 і checkpoint 263 незмінні. Пріоритет не перевірявся.

## 1. Конструкція

R=D_wall=rho=1, масштабовані координати MAG-011, fixed lifting MAG-019. Нижчі b8,b12,b16 залишено точно як у контрольній калібровці MAG-023. Три варіанти:
base: b20=b24=0;
b20: b20 визначено центральною компенсацією, b24=0;
control: b20 і b24 визначено послідовною центральною компенсацією.
На D=22 (перед компенсацією) у всіх трьох відтворено M=0.03866767363852726, Delta=0.07382140283456012, min||P||∞=0.02145765656554798 з MAG-023. Прийнято D=22 із відповідним b20.
При b20=0:
g24(0)=85944463838793409257203271264420816511668705600860932509824610208827831376627061/8300334294691966488716835020536041670302169664162620294924846003283558400000.
sigma20=-63285392261/21384.
Тому b20=-g24(0)/sigma20=
85944463838793409257203271264420816511668705600860932509824610208827831376627061/24564623631547506051436201591332088832459523082487189462117395568313603037593600000
≈0.0034987087580864813.
Після перерахунку D=22 центральна різниця R12-R10 на D=24 точно 0. Компенсовано весь D=24, виконано fit наступного степеня, отримано H26.

З фіксованим b20 і b24=0, після компенсації D=26:
g28(0)=43607922077019555363859243498440768174569318923650655226279378242430068974710909843700155964943331891317/234222983768791549230607416580825475859327158513763697595248738023361369349049000995460218880000000.
sigma24=-96302513308/1365.
b24=-g28(0)/sigma24=
43607922077019555363859243498440768174569318923650655226279378242430068974710909843700155964943331891317/16524734074310268252643595528350509338145264775602603654823244828619021162366223234805430751850397696000000
≈0.002638948492660674.
Після перерахунку D=26 центральна різниця R14-R12 на D=28 точно 0. Компенсовано D=28 і fit наступного степеня у control, виміряно H30. Аналогічно для b20-only компенсовано D=28 і виміряно H30. D30 не компенсовано. У base прийнято D26, D28 лише виміряно. Це точна послідовна стратегія без зміни нижчих b.

## 2. Метрики фізичних залишків та однорідних поправок

Позначення M=max|H_i|, Delta=max|R_(i+2)-R_i| (MAG-018,019); minP=min_eps||P||∞ через точний однорідний мінімакс MAG-018, κ_sc=-2/9. У D divisible by 4 eps визначає центральна умова. Для інших D це оцінка можливого однорідного обернення, а не твердження, що у фактичній скалярній схемі обрано саме цей мінімум. Значення нижче — округлення QQ.

| D | variant | M | Delta | minP |
|---|---|---:|---:|---:|
| 22 | all | 0.03866767363852726 | 0.07382140283456012 | 0.02145765656554798 |
| 24 | base | 5725.663530366919 | 10354.337643214512 | 8110.518540750884 |
| 24 | b20/control | 0.04335012402092072 | 0.08788954104866575 | 0.011294651116494402 |
| 26 | base | 47088.54994171938 | 22899.468201131975 | 1766.2720565969469 |
| 26 | b20/control | 0.39715729237975117 | 0.26455013314169107 | 0.06910805837009085 |
| 28 | base | 2105356.1725873104 | 3411340.747770206 | 2829458.4066791944 |
| 28 | b20 | 115938.85546131157 | 186181.22515280664 | 154423.75054991906 |
| 28 | control | 0.26498864876774425 | 1.1140022209586034 | 0.18220853319927482 |
| 30 | b20 | 1161198.0522340657 | 481934.66267360427 | 34515.18205262715 |
| 30 | control | 7.072978671974615 | 3.6380439737825636 | 0.9499216398064866 |

Control g24=g28=0 exactly, not other gaps. M24 decreased 132079.5190 times, holdout M26 decreased 118563.9817 times compared to base. Adding b24 decreases M28 relative to b20 by 437523.8562 times, holdout M30 by 164173.8377 times. Relative smoothness Xi_D=D Delta/M is not systematically improved (e.g. D24 43.4018 -> 48.6584, D28 b20 44.9640 -> control approximately 117.71). Absolute minP grows within controlled sequence: 0.00392048 (D20), 0.02145766 (D22), 0.01129465 (D24), 0.06910806 (D26), 0.18220853 (D28), 0.94992164 (D30). M30 notably larger than M28. Hence no conclusion of bounded norms, exponential growth estimates or convergence; central control can redistribute residual to other components. The new b coefficients decrease numerically over this finite range (b8~0.01390, b12~0.007689, b16~0.004941, b20~0.003499, b24~0.002639), but that is not an estimate of limsup |b_m|^(1/m). Comparisons at fixed scaling and lifting only.

## 3. Reproducibility and verification

Python/SymPy 1.14.0, QQ, PythonMPQ, local MAG-023 saved q22-True.pkl (pre-correction D22) as starting checkpoint. When raising total degree N, restore the entire geometric basis representation from the truncated checkpoint: subtract u and sequentially homogeneous remnants of each degree d, add coefficient times u^i w^j for each (i,j) in remainder. Assert i>=2, j even, exact equality through old recorded degree, and lower residual zero. This preserves higher geometric tails (not simply zero-padding). The first runs using individual QQ products hit a 17-second limit after measuring D24 and after accepting D24, respectively. Replaced polynomial multiplication with exact common-denominator integer convolution: denominators A=lcm of a_i denominators, B=lcm of b_j denominators, integer numerator sums truncated by total degree, convert to QQ with common denominator AB. Lagrange–Bürmann and small-jet columns MAG-023 retained. New multiplication does not change arithmetic or equations. Reproduced measured H24 exactly across implementations. Four final exact runs completed exit 0: baseline to D24 (initial), b20 continuation from D24 to D28, control from D26 to D30, base continuation from D24 to D28, plus b20-only continuation from D28 to D30 (five successful runs counting initial baseline). Explicit postprocessing asserted both central gaps exactly zero. All lower E assertions after every accepted correction and fit passed. Local files /tmp/mag024.py, /tmp/mag024-integer.py and /tmp/mag024-{base,control,nextint,final,baseline,no24}.log. [MAG-024-recursive-control.py](../scripts/MAG-024-recursive-control.py) packages equivalent algorithms with exact fractions and asserts central gaps. It runs from origin instead of using temporary local pickle checkpoints; the repository wrapper itself was not separately executed this turn. Commands python MAG-024-recursive-control.py base / b20 / control. --direct optional, not executed here. No trajectories.

Next bounded step: quantify noncentral residual response (fixed offsets from center) through MAG-022 stencil, or choose weighted lookahead objective including the adjacent unconstrained block, not merely continue the central sequence to higher D. In particular analyze the increase at D30. Analytic CHM OPEN.
