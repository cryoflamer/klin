# 89. Критичне масштабування різниць дій золотої послідовності

2026-12-03. Продовження 80,82,88. PROVEN: параметрична похідна дискретної дії на гладкій гілці періодичної орбіти. FORMAL/CONDITIONAL: finite-size scaling estimator. NUMERICAL: 86 unique pairs of orbits up to n=7985; two estimates consistent with known golden twist-map exponent near 3.01172. OPEN: variational minimizing/minimax identification, exact annular twist, convergence to irrational cantorus and rigorous exponent. No fundamental quantum of action derived.

## 1. Known prediction and scope

For the golden class of area-preserving twist maps, renormalization predicts the cantorus flux exponent ν≈3.011722, potentially with log-periodic modulation rather than a pure power law. See N. Miguel, C. Simó, A. Vieiro, Effect of Islands in Diffusive Properties of the Standard Map for Large Parameter Values, Foundations of Computational Mathematics 15 (2015), 89–123, DOI 10.1007/s10208-014-9210-3 (bibliographic record and indexed section on the exponent checked, not full-paper audit); R.S. MacKay, J.D. Meiss, I.C. Percival, Transport in Hamiltonian systems, Physica D 13 (1984), 55–81, DOI 10.1016/0167-2789(84)90270-7 (publisher abstract checked). Known exponent is comparison benchmark, not novel and not imposed in numerical continuation. Neither applicability of all twist-map hypotheses to G=F^5 nor exact irrational flux established.

## 2. Exact sensitivity and continuation

Same f=sin lens chart, P=sin X, Y, t=asin P+Y. F(P,Y)=(u,asin u−t), u=k sin t−P; G=F^5. Use q-convergents p/q=21/55,34/89,55/144,89/233,144/377,233/610,377/987,610/1597; full F periods n=5q=275,445,720,1165,1885,3050,4935,7985. Rotation is −p/q around elliptic 5-cycle. Roots on reversor lines as in 80: odd n starts on Y=0, half iterate on P=k sin t/2; even n starts and ends half iterate on same reversor line. Compute exact analytic Jacobian and k tangent. At fixed initial coordinate, ∂_k F=(sin t,sin t/sqrt(1−u²)); iterate v_{j+1}=DF v_j+∂_k F. If scalar shooting equation g(x,k)=0 and g_x≠0, x'(k)=−g_k/g_x, used for predictor; Newton corrector. Even initial condition on P=k sin t/2 includes its explicit k derivative. Initial no-predictor runs failed for n720,1885,3050; analytic predictor resolved them. Closure residual and winding reject spurious roots. New high-period seed guesses from neighboring convergents, no assumed action ratios.

For stationary cyclic action W(k)=Σ_j [2(1−cos((t_j+t_(j+1))/2))−k(1−cos t_j)], chain-rule terms involving dt_j/dk cancel by discrete Euler–Lagrange stationarity. Hence exactly, on a differentiable periodic branch,
$$W'(k)=-\sum_j (1-\cos t_j).$$
For positive gap w=|W_A−W_B|≠0 differentiate with corresponding sign. This avoids finite differences of small differences of large actions. No assumption about branch stability; the positive-residue branch can have R>1 above breakup, so do not call it elliptic there.

## 3. New numerical results

42 decimal digits mpmath 1.3.0; 22 Newton iterations max, scalar residual <1e−31, step limit 5e−5, full orbit closure <1e−25 and minimum distance of initial point to any other point >1e−9. Actual max high precision closure 3.7525e−30; independent float64 winding in normalized positive metric of 5-cycle matches −p for all 172 orbits in 86 unique (n,k) pairs; max float64 closure 3.06e−8 (amplification for long unstable orbits). Not rigorous interval certification, and winding does not prove rotational ordering/minimization.

At k=1.497461:
|n|w|w'|R positive branch|
|---:|---:|---:|---:|
|720|1.3119212205812522813e−10|4.9373360147660098785e−6|.262736472191045|
|1885|6.7734107154646208599e−12|6.8109426886417002244e−7|.253593459510335|
|3050|1.5190552349053184896e−12|2.4971390149113028518e−7|.245136973892107|
|4935|3.5352447509683374579e−13|9.4505717477105645056e−8|.248453816546208|
|7985|8.0089047426015767329e−14|3.491334828264060469e−8|.243529959813764|

Log-linear interpolation of R between k=1.497461 and 1.497462 gives R=.25 estimated thresholds n3050 1.4974611127163, n4935 1.4974610218550, n7985 1.4974610567072. These are interpolation estimates, not solved roots or rigorous bracket of critical k. Refine prior candidate k_c≈1.497461; possible value near 1.49746105; no claimed exact last digits.

At k=1.4975:
|n|w|
|---:|---:|
|275|4.495293795528101e−9|
|445|1.250060705453695e−9|
|720|5.379067198054740e−10|
|1165|2.733130491033820e−10|
|1885|2.064316958675598e−10|
|3050|1.927775606789936e−10|
|4935|1.919813627702262e−10|

Last two differ by .4147% relative to n4935. J4935=w/(2π)=3.05547828664e−11; independently measured earlier finite-band C=1.90216562928e−10 (88) is .990807 of w4935, but these are different observables, and no proof that C equals limiting flux. Earlier C has sampling/geometry uncertainty; closeness is a numerical comparison, not exact identity. n7985 could only be completed through k=1.49747 in time allotted; at that k action gaps still decrease appreciably, so no asymptotic flux estimate at smallest detuning.

## 4. Two diagnostics for exponent

Let j enumerate Fibonacci convergents. Conditional single-relevant-field scaling ansatz w_j(k)≈Λ^(−j) H(δ^j (k−k_c)), with possible cycle effects/irrelevant corrections. If H(0) and H'(0) nonzero, at true k_c, g_j=w_(j+1)/w_j→Λ^−1, d_j=(w'_(j+1)/w_(j+1))/(w'_j/w_j)→δ. If scaling matches a positive finite infinite-period flux on supercritical side, exponent ν=log Λ/log δ. Therefore estimate ν_j=−log g_j/log d_j. For two-step comparison use j+2 with same formula, mitigating alternating corrections. This is conditional derivation, not a proof that actual map has this scaling. At a slightly wrong k_c, estimates drift at high j (as seen at 1.49746). 

Two-step estimates at k=1.497461:
|n→n'|w ratio|log derivative ratio|ν|
|---|---:|---:|---:|
|720→1885|.05162970618|2.67186731836|3.01559384|
|1885→4935|.05219297780|2.65851296152|3.01995008|
|3050→7985|.05272293303|2.65185160798|3.01735993|
Single-step late estimates 3.04134,2.99832,3.03629. Two-step area scale factor inverse ≈19, parameter scale ≈2.65, consistent with golden scaling. Values not independent statistical samples or confidence interval. At k=1.49746, last two-step estimates 3.1807,3.2816, showing critical parameter sensitivity. At 1.497461, three two-step estimates ~0.13–0.27% above reference 3.011722.

Separate supercritical diagnostic ν_eff,n=(k−k_ref) w'_n/w_n, k_ref=1.497461 fixed independently from residue/previous study. 
|k|w3050|w4935|ν_eff3050|ν_eff4935|
|---:|---:|---:|---:|---:|
|1.49747|6.4022661932e−12|3.4239887033e−12|1.38214|2.06020|
|1.49748|2.6441630316e−11|2.2857801820e−11|2.43102|2.88811|
|1.49749|8.1569179105e−11|7.9515903347e−11|2.84300|2.97610|
|1.497495|1.2898896613e−10|1.2766689018e−10|2.91195|2.97572|
|1.4975|1.9277756068e−10|1.9198136277e−10|2.94148|2.97094|
At k=1.49747 n7985 ν_eff=2.71516, better than n4935 but not yet converged. Cubic amplitude w4935/(k−k_ref)^3=3260.32,3248.19,3236.42 for last three points (last value rounded). Thus practical near-cubic proxy J≈(3.25e3/2π)(k−k_ref)^3 over k≈1.49749–1.4975. This is empirical local approximation, not universal prefactor or established asymptotic. A finite q has nonzero gap even at k_c, so taking k→k_c at fixed q does not measure the infinite-period critical exponent. Both diagnostics use same action calculation, different regimes, not wholly independent numerical methods. No fitting of ν to benchmark used.

## 5. Reproduction and limitations

Actual local /tmp/klin89/gaps.py and analyse.py, saved as scripts/89. NumPy 2.3.5, SciPy 1.17.0, mpmath 1.3.0; deterministic. Commands: python gaps.py n with default k grid for n275,445,1165 (9 points each; original continuation used secant predictor, subsequently analytic predictor implemented). For n720,1885,3050,4935 use arguments 1.49746 1.497461 1.497462 1.497464 1.497466 1.497468 1.49747 1.497475 1.49748 1.497485 1.49749 1.497495 1.4975. For n7985 stop at 1.49747 (7 points), longer combined run timed out. n4935 final point recovered separately by secant extrapolation of last two roots then calling solve(x,k,4935,2); source gap solver identical. Save JSON output as .out files in one directory, run python analyse.py directory. Records 27+52+7=86. Initial failed predictor runs retained locally but excluded; raw JSON not committed separately. No proof of global twist or minimax branch identification. No physical lens branch audit or quantum transport computation. No manuscript changes.

Next: independent check of universality in wedge quadratic family f=x+x²/2 (or other odd f), golden rotation around a selected stable periodic orbit; compare same two-step diagnostics and identify possible twist/non-twist differences. Also verify actual supercritical cantorus flux via variational ordering/minimizing branches before asserting a true J*(k). The observed exponent is dimensionless, while amplitude depends on canonical normalization and parameter. The result supports a universal scaling class, not a unique nonzero ℏ.
