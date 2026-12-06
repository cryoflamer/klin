# MAG-032. Асимптотична лінійна втрата у спільному оберненні повернення

2026-12-06, #50, окремий скінченний крок за запитом автора. PROVEN у фіксованому return-only canonical lifting MAG-031: точні раціональні формули чотирьох fixed-offset коефіцієнтів спільної відповіді (для достатньо великих n), їхні асимптотики, liminf M_n/n>=1/672 і M_n=Theta(n). VERIFIED 12 точних порівнянь зі скінченним прямим алгоритмом MAG-031 при n=12,16,24,32. CONJECTURE загальна fixed-offset формула для j>=1, рівність границі мінімаксу нижній межі. OPEN повний one-step lift обох інволюцій, інші калібровки, повна нелінійна рекурсія та аналітична збіжність. Вихідний HEAD 1c61959a28a49e044450cf2d9021f3bd05b32a44. #9/#10, checkpoint 263 незмінні; D30 не компенсовано. Зовнішній пріоритет не перевірено.

## 1. Об'єкт та конвенції

R=D_wall=rho=1, scaled κ=-2/9, common canonical H4=−x²y²/9, H5=0, H6=−(x⁴y²+x²y⁴)/108, MAG-030–031. n=4l>=8, D=n+4, C=D/2, N_n=binom(D,C). Попередній тестовий генератор G_n=x^(n/2−1)y^(n/2+1)−transpose. Вільна варіація функціонального коду df=t[x^n−2n x^(n+1)/(3(n+1))]+... з тимчасовим df_(n+2)=0. З MAG-031, W=K_(n+2) B_(n+2) компенсує leading code variation, odd-degree lift W_(n+1) не впливає на D=n+4 бо H5=0. Z_D^s=Sym_even-even({H6,W}−B_(n+4)). After mandatory central compensation:
A=K_D{H6,G_n}, V=K_D Z_D^s.
A_j,V_j означають незалежні коефіцієнти при x^(C−2j−1)y^(C+2j−1)−transpose, j=1..(C−4)/2. M_n=min_(t real) max_j |A_j+tV_j|. This is exactly the return-only projected coefficient metric of MAG-031, not norm of the whole coordinate transform or all gauge choices. G_n is a test input, not actual measured nonlinear forcing.

## 2. Exact local symbolic stencil without interpolation

Use exact canonical target F and df derivative MAG-031. Only low jet F through degree 5 is needed because dF starts degree n and we extract dT through n+3. Define T_k=F^k, k=0..4, truncated to degree 5. Chain rule:
dT_4= sum_(k=0..3) D T_(3−k)(T_(k+1)) dF(T_k).
This identity is the same four-step linearization as MAG-031, but evaluated as a finite sum of terms of the form w(n,x,y) z(x,y)^(n+e), with rational-in-n polynomial weight w and e in {-1,0,1}. Indeed dY uses df' powers n−1,n, dU uses df(S),df(x),df(U) powers n,n+1, and low-jet multipliers; dF second component adds f''(U)V dU, df'(U)V etc. Include varying area chart exactly via dY=−y h² df'. Substitute each T_k into base and weight and multiply downstream matrix. Terms that cannot reach degree n+3 are discarded by total-degree grading.

Write z=ell+z_>=2. Through degree n+3 the expansion z^(n+e)=sum_(a=0..4) falling(n+e,a)/a! ell^(n+e−a) (z_>=2)^a is exact after truncation, since a raises degree by at least a and e>=−1. This is a finite symbolic operation. Expand the low polynomial weight times (z_>=2)^a as monomials. Every resulting term is c(n)x^p y^q ell^(n+e−a). ell is ±x, ±y, ±x±y, since linear target is quarter rotation and native S=x+y. For fixed central offset b, axis-only ell contributes zero for sufficiently large n (one exponent stays bounded). For mixed ell, normalized coefficient at x^(n/2+b) is
c(n) sign_x^((b−p) mod 2) sign_y^((e−a−b+p) mod 2)
 * br(e−a,b−p),
br(e,b)=binom(n+e,n/2+b)/N_n.
n/2 even. For fixed shifts, br is an exact rational function of n by finite factorial ratios: (n+4)! ratio with offset e−4 divided by two (n/2+2)! ratios with offsets b−2,e−b−2. Negative offsets use reciprocal falling products. Hence the entire coefficient stencil is exact rational for fixed b in the interior; not a fit to values of n. Explicit executable arithmetic in MAG-032-coupled-asymptotic.py; 311 terms in x component and 322 in y component at retained degrees n+1,n+3, before coefficient simplification.

At degree n+3 log correction in x component is exactly
−(D dT_(n+1) T_3 + D T_3 dT_(n+1))_x/2,
where T_3 denotes homogeneous cubic vector of T_4−id in this formula only, not F^3; T_3=X_H4. Leading dT_(n+1)=X_B_(n+2) known exactly by MAG-009. Higher log terms cannot contribute. Thus B_(n+4) at x^(n/2+b)y^(n/2+4−b), normalized by N_n, equals the extracted x-component coefficient of degree n+3 after log correction divided by n/2+4−b. This is exact because canonical differential is Hamiltonian. The script obtains W by coefficient division of B_(n+2), computes bracket with H6, symmetrizes b<->4−b, then subtracts central coefficient times β_(C−2j), divides by κ*4j. All steps use QQ(n).

## 3. Rational formulas and fixed-offset limits

Let v_j=V_j/N_n. First two exact simplified formulas (for sufficiently large n divisible by 4):
v_1=−(3n^7+10n^6−320n^4−1344n³−896n²+1536n−4608)/(576 n²(n+1)(n+3)(n+6)(n+8)),
v_2=−(n−2)(3n^7−22n^6+144n^5+1952n^4−25152n³−50560n²+7680n−23040)/(1440 n(n+1)(n+3)(n+6)(n+8)(n+10)(n+12)).
v_3,v_4 are printed by the same stencil, and leading terms obtained by exact rational limits:
j=1: v_j/n -> −1/192;
j=2: −1/480;
j=3: −3/2240;
j=4: −1/1008.
These four values suggest v_j/n -> −j/[64(4j²−1)] for arbitrary fixed j, but this statement for j>=5 remains CONJECTURE. No growing-j uniform estimate was proved.

Physical-only response A follows directly from MAG-030:
A_1=[6−n−2(n+6)β_1]/96;
A_j=−(n+6)β_j/(48j) for j>=2,
β_j=B_(C−2j)/B_C. Since β_j->1 at fixed j,
A_1/n -> −1/32; A_j/n -> −1/(48j) for j>=2.
Thus A_2/A_1 -> 1/3 whereas V_2/V_1 -> 2/5. Already the first two modes prevent exact leading simultaneous cancellation.

## 4. Rigorous lower bound for optimized response

For any t,
max(|A_1+tV_1|,|A_2+tV_2|)
>= |A_1 V_2−A_2 V_1|/(|V_1|+|V_2|).
This follows by eliminating t in the determinant combination and triangle inequality; denominator nonzero for sufficiently large n. Since n>0,N_n>0, using §3,
liminf M_n/n >=
|(-1/32)(-1/480)−(-1/96)(-1/192)|/(1/192+1/480)
=1/672.
Upper bound: choose t=0, M_n<=max_j |A_j|. β_j<=1, for j>=2 |A_j|<=(n+6)/96; A_1/n ->−1/32. Therefore max_j |A_j|/n ->1/32, and
1/672 <= liminf M_n/n <= limsup M_n/n <=1/32.
Hence M_n=Theta(n). This is a positive lower bound in the *fixed return-only lifting* after optimization of the single previous free code coefficient and obligatory current central compensation. Asymptotically at least 1/21 (4.7619%) of unoptimized physical-only coefficient maximum survives in this metric, even though at n=12..32 MAG-031 finite ratios were smaller. Do not infer monotonicity. This also bounds the projected generator sup norm below by coefficient extraction, not optimized full sup norm upper.

Pair-only asymptotic minimax can achieve 1/672 with t N_n -> −40/7, balancing first two limits. This is not a proof that the full-profile optimum tends to 1/672: need uniform control of remaining j and actual t. No need for such a claim to prove linear order. The model input is admissible and uses the actual physical and target low operators, but the proof neither demonstrates factorial growth of the actual Q coefficients nor rules out alternative higher-order lifting or simultaneous multiple code variations. In particular cannot claim nonexistence of analytic CHM.

## 5. Verification and reproducibility

Executed /tmp/mag032.py (symbolic rational stencil; fixed offsets j=1..4, limits and selected rational values) and /tmp/mag032-check.py (direct MAG-031 run via separate namespace n=12,16,24,32; exact comparison of V1,V2 at n12,16 and V1..V4 at n24,32). 12/12 coefficient comparisons PASS, direct MAG-031 minimax values reproduced exactly. The first attempt to invoke the local check used an unsupported tool argument and did not execute; retried successfully. No new full physical scalar Q jets, trajectory integrations or full one-step conjugacy calculations. [Script](../scripts/MAG-032-coupled-asymptotic.py) packages the same local algorithms with relative path to MAG-031 and optional --check, plus symbolic limit and lower-bound assertions. Repository wrapper not separately executed. Next bounded direction: inspect the linearized pair of involutions in the same canonical chart and the freedom of intermediate homogeneous lifts. Determine whether actual one-step consistency enforces the measured projected response or supplies additional cancellation. If fixed lifting is forced, seek controlled Gevrey or analytic majorant for the actual forcing rather than extrapolating the test-input obstruction. Full analytical CHM OPEN.
