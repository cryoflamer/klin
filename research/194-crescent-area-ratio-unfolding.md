# 194. Monotone resonance-area ratio in the unequal-radius crescent unfolding

2026-12-04. PROVEN strict monotonicity and endpoint asymptotics of the limiting area ratio for d>0, along fixed weighted rays near the equal-radius 1:3 resonance. NUMERICAL quadratures and high-precision exact-map field checks. Extends 186,193. No manuscript changes or priority claim.

## Weighted scaling and saddle normalization

R1=1, R2=1+epsilon, d=D-D0(eta)>0, c=3sqrt(3)/128. Set lambda=(d/c)^(1/4), xi=3epsilon/(32 sqrt(c d)); fix xi real as lambda tends to zero, so epsilon=(32c/3)xi lambda². The generator of 186 divided by c lambda^6 in the scaled phase coordinates is
h=6u+xi u²-k u³, u=q²+p², k=3-sin6theta.
The canonical area scale is lambda². The limiting topology for every finite xi is the central minimum, six maxima at k=2 and six saddles at k=4, each at the unique positive radial critical value for its k. The stationary values at k=2 exceed the saddle value strictly, since decreasing k increases the function at every u>0. Both radial roots of the saddle level exist for every angle except that they coincide at saddle directions. The same nested regular domains as 193 result.

Let u_s=(xi+sqrt(xi²+72))/12, B=xi/u_s, v=u/u_s, and angular variable phi=6(theta-theta_s), so k=3+cos phi. The saddle energy in units u_s³ is 8-B. From 6/u_s²=12-2B obtain the exact level equation
(v-1)²(4v+8-B)=(1-cos phi)v³.
B ranges strictly increasingly from -infinity to 6 as xi ranges over the real line (B=6-3/u_s², u_s strictly increasing). For 0<phi<2pi, there are two positive roots v_-<1<v_+; at phi=0,2pi both equal 1. Uniqueness follows from the unique positive maximum of the original cubic in u; for B=6 the cubic is proportional to v²(6-kv), also with unique positive maximum.

## Strict monotonicity

Write g(v,B)=(v-1)²(4v+8-B)-(1-cos phi)v³. For v>0, g_B=-(v-1)²<0 except at 1. g positive at 0, negative at 1, positive at infinity (k>=2). Its positive roots are simple for non-saddle angles by the unique-maximum argument, hence g_v<0 at v_- and >0 at v_+. Implicit differentiation gives dv/dB=(v-1)²/g_v. Therefore v_- strictly decreases and v_+ strictly increases for each nonsaddle angle.

Define C(B)=(1/2) integral_0^(2pi) v_- dphi, L(B)=(1/12) integral_0^(2pi)(v_+-v_-)dphi. Then C strictly decreases, L strictly increases, and
A_c ~ lambda² u_s C(B), A_lobe ~ lambda² u_s L(B), ratio R(xi)=L(B)/C(B)
strictly increases with xi. This does not say the unscaled central area decreases (u_s increases). Both physical area factors cancel in the ratio. At xi=0 the ratio is 0.141103370499925... as in 193. It is path-dependent in the two-parameter limit, not a single invariant of all crescents.

## Limits of the scaling function

xi -> +infinity: B -> 6, the limiting polynomial is (v-1)²(4v+2)=(1-cos phi)v³. The bounded positive roots extend continuously to B=6 (double roots at saddle angles); dominated convergence yields finite positive R(+infinity)=L(6)/C(6). Quadrature gives C(6)=2.3744245498849703, L(6)=0.5891376536495744, ratio 0.24811807714762524. This value is numerical, not a closed-form identity with 1/4.

xi -> -infinity: B -> -infinity, put Z=-B. The positive roots converge uniformly to 1 (from the factored equation, or by bounding g away from its roots outside a neighborhood of 1; outer root remains <=4). Then sqrt(Z)(v_+-1) -> sqrt(1-cos phi), sqrt(Z)(1-v_-) -> sqrt(1-cos phi), uniformly, directly by dividing the factored equation by Z. Hence C -> pi, sqrt(Z)L -> (1/6) integral_0^(2pi) sqrt(1-cos phi)dphi = 2sqrt(2)/3. Since u_s ~ 3/|xi|, Z ~ xi²/3,
R(xi) ~ 2sqrt(6)/(3pi |xi|).
Thus ratio tends to zero on negative side. These endpoint limits are limits of the scaling function AFTER the fixed-xi weighted limit; no claim of uniform control for unbounded xi(lambda) or fixed unequal radii.

## Exact-map scope

For each fixed finite xi the odd analytic six-hit return in scaled canonical coordinates is Id+c lambda^4 X_h+O(lambda^6) on compact sets in finite C^k by 186. The fixed chart of 185 differs from the smooth radius-dependent normalization by Id+O(lambda²), which changes only the remainder. For every finite xi, saddle and center/maxima are nondegenerate, closed nested energy contours have analytic periods diverging at saddle levels. The same invariant-curve argument of 193 applies separately in each prescribed closed scaled domain (central disk and each lobe), yielding asymptotic physical normalized trapped areas as above. This does not identify exact heteroclinic connections, outermost KAM curves, or a global trapped set; no claim for d<=0 or fixed nonzero epsilon. The scaling ratio is unchanged by canonical coordinate changes when comparing corresponding domains; its dependence on xi shows it is not a universal constant of the full unfolding. No implication of a physical quantum of action; see 192.

## Numerical verification and reproduction

research/scripts/194/verify.py, Python3.13.5, NumPy2.3.5, SciPy1.17.0, mpmath1.3.0. Seventeen xi values from -1000 to +1000 plus B=6 limit. Independent angle-root (Brent) and radial angular-fraction quadratures in float64; largest absolute discrepancy of C or L among 17 rows 8.881784197001252e-16 (agreement, not an interval error bound). The first integral uses 1-cos phi=2sin²(phi/2), avoids subtraction near saddles. The independent radial integral uses the fraction of angles where (1-cos phi) exceeds (v-1)²(4v+8-B)/v³. All seventeen ratios strictly increasing. At xi=-1000, |xi|R=.5205987534563, predicted asymptotic .5197978674891. At xi=+1000 R=.248114658008. At xi=-2,0,+2 R=.114379757740,.141103370500,.167458602714.

Independent direct six-hit sine/arcsine map tests in the fixed canonical chart, 65 decimal working precision: xi=-2,0,2, lambda=.01,.003,.001, two fixed samples per combination, eighteen field checks. Maximum component discrepancies at lambda=.01 -> .001: xi=-2, .00775001323 -> .0000775094005; xi=0, .000844681984 -> .00000844539331; xi=2, .00259501826 -> .0000259344460. Consistent with O(lambda²) field error; no numerical measurement of exact KAM areas or independent geometric tracing in this checkpoint. All quadrature rows, 55-digit decimal field comparisons, source and stdout stored. Run cd research/scripts/194; python verify.py. No random inputs. Next optional: d<0 bifurcation and areas (distinct topology), or compare this scaling function to another system with the same weighted generator; current d>0 question resolved.
