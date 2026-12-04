# 246. Exact axis continuation and geometric origin of the odd single-function code

2026-12-05. PROVEN exact boundary reduction of scalar CHM condition 245 at critical golden geometry, with fixed physical angular axis parameter; explicit analytic family of axis-compatible codes and exact factorization of remaining interior residual. VERIFIED symbolic series and 55-digit numerical checks. NUMERICAL nonzero interior residual of a particular analytic continuation of the 244 jet. OPEN existence of exact mixed invariant, unrestricted CHM conjugacy. No new high-order fit, no manuscript/issue changes, priority not checked.

## 1. Coordinates and normalization

R=D=1, rho=sqrt(3)/2, h=1/sqrt(2), normalized form omega=dX wedge dY/h. v=rho²-|C|², theta=arg C+delta(v), delta from 207. A(v)=(1-v)/2, B(v)=sqrt(3/4-v-A(v)²)>0. Then
X=A cos theta+B sin theta, Y=-B cos theta+A sin theta,
omega=dtheta wedge dv/(2h), I_B(v,theta)=(v,-theta).
w=(4/(3h))(3/4-v) sin theta is exactly the w of 244. I_A(X,Y)=(1-X,Y), and its v-coordinate is V=v+2X-1. At v=0,
V=T(theta)=cos theta-1+sqrt(2) sin theta,
theta(I_A C)=0,
V_v=D(theta)=1-cos theta-sin theta/sqrt(2).
T'(0)=sqrt(2); the two axes v=0 and V=0 meet transversely. These are exact local coordinates and formulas.

Seek q(v,theta) even in theta, q(0,theta)=0, q_v(0,theta)=1. The last condition is an additional choice: if exact p exists, {p,q}=1 implies p_theta(0,theta)=1/(2h)=1/sqrt(2), hence normalized CHM axis parameter sqrt(2)p=theta. This is not a claim that every possible conjugacy permits that normalization. Define b(v)=q(v,0), K(theta)=q_vv(0,theta), necessarily even. Write r=q composed with I_A, s=r+q, J={r,q}=2h(r_theta q_v-r_v q_theta). For exact CHM, b(T(theta))=sqrt(2)f(theta) and J=j(s), j(s)=2f'(f^{-1}(s/sqrt(2))) by 245. Use H(theta)=1/f'(theta), not the physical height h.

## 2. Axis and first normal derivative

On v=0, r=b(T), r_v=b'(T)D because the theta derivative of q at theta=0 vanishes, r_theta=b'(T)T'. q_theta=0, q_v=1, q_theta_v=0. Consequently J=2h b'T'=2f'(theta), which already equals j(s). Differentiate J=j(s) with respect to v on the axis:
2h[(b'' T' D+b' D')+b'T'K]=j'(b)(b'D+1).
Here b',b'' evaluated at T(theta), j'(b)=2h(b''T'^2+b'T'')/(b'T'). Solving yields the exact necessary condition
K(theta)= f''/(sqrt(2) f'^2)+(D T''-D'T')/(T')²
= -H'(theta)/sqrt(2) -(D/T')'.
Integrate with H(0)=1, D(0)=0:
H(theta)=H_geom(theta)-sqrt(2) integral_0^theta K(t)dt,
H_geom=1-sqrt(2)D/T'=sqrt(2)(2 cos theta-1)/(sqrt(2)cos theta-sin theta).
Conversely any local analytic even K gives analytic H, H(0)=1, f(theta)=integral_0^theta dt/H(t), b(v)=sqrt(2)f(T^{-1}(v)); the boundary equations J=j(s), d_v(J-j(s))=0 then hold for any even analytic extension q with these b, K, and q_v(0,theta)=1. Compatibility b(0)=0,b'(0)=1,b''(0)=K(0) follows directly by differentiating the definition (H_geom'(0)=sqrt(2)/2, T''(0)=-1). Thus there is no additional unknown odd function in the boundary equations once K is given.

The even part H_even is independent of K, since the primitive of an even function with zero initial value is odd. Averaging H_geom at ±theta gives
H_even=2 cos theta(2 cos theta-1)/(3 cos² theta-1)
=1+(cos theta-1)²/(3 cos² theta-1).
This rederives the exact axis code 220 without computing a four-step monodromy; it is conditional on the physical angle normalization. K encodes precisely the free odd part: H_odd=H_geom,odd-sqrt(2) integral K. In particular the old odd f candidate corresponds to a particular nonzero K, not to the absence of transverse dependence.

## 3. An exact analytic candidate consistent with 244–245

In 244 all terms linear in v except v vanish; the only quadratic-in-v correction is (7/64)v²w⁴. Since w(0,theta)=sqrt(2) sin theta,
K(theta)=(7/8)sin⁴ theta.
Select this entire analytic function as a candidate (not unique, not proved to solve the interior). The resulting exact axis-compatible reciprocal derivative is
H=H_geom-(7sqrt(2)/8)[3theta/8-sin(2theta)/4+sin(4theta)/32].
f(theta)=integral_0^theta dt/H(t).
Its expansion through degree 6 is 1+sqrt(2)theta/2+sqrt(2)theta³/6+theta⁴/8-11sqrt(2)theta⁵/240+theta⁶/6, exactly 245. Thus f has the same seventh jet. The correction changes the theta^5 coefficient by -7sqrt(2)/40 relative to K=0; the nonzero transverse coefficient of 244 explains the change in the odd code. This is a boundary mechanism, not proof of global sector-flow decomposition or exact conjugacy.

Construct explicit analytic extension q_cand=b(v)+(7/64)v²w⁴+v³w²[1/24+(109/576)v+(3599/5760)v²], b(v)=sqrt(2)f(atan(sqrt(2))-acos((1+v)/sqrt(3))). It agrees with 244 through degree 7 (b via 245) and has exact boundary data; no free coefficient fitting. More generally with this K, all analytic extensions with fixed b, q_v(0,theta)=1 and given K are
q=b(v)+(7/64)v²w⁴+v³w² G(v,w²)
with arbitrary analytic G. For general K, replace quadratic term by (v²/2)(K(arcsin(w/sqrt(2)))-K(0)); the rest has the same divisibility. Proof by analytic expansion in v and w². In these coordinates theta=0 iff w=0.

## 4. Exact factorization of remaining equation

For any such extension define E=J-j(s). It is analytic and I_A invariant: r,q are interchanged and omega changes sign, hence J and s unchanged. Section 2 implies E and E_v vanish on v=0, so E divisible by v². By I_A invariance E also divisible by V². Since v,V are independent local coordinates (det nonzero), both factors can be removed simultaneously:
E=v² V² L(v,V), L(V,v)=L(v,V).
This is an exact reduction, not an order estimate. CHM condition for this boundary normalization is now L=0, an analytic equation for the remaining interior G (and potentially K if allowed to vary). Boundary values and first normal conditions alone cannot prove L=0. For q_cand, E=O(7) from accepted seventh jet so L=O(3), but no claim about the leading coefficient from the numerical sample. Future work can use the regularized residual instead of dividing by small axis quantities numerically or indefinitely refitting the whole map.

## 5. Verification

python research/scripts/246-magnetic-axis-continuation.py; actually executed SymPy 1.14.0 (exact Taylor check) and mpmath 1.3.0, 55 dps, analytic derivatives of b, polynomial extension, differentiation via mpmath for geometry and J. No random seed, orbit integration, expensive state or interval certification. Seven axis angles -.12,-.06,-.02,0,.02,.06,.12. Maximum errors J-j(s), E_v, q_vv-K, H_even-exact: 2.0391576e-56,2.0391576e-56,2.4892061e-60,2.0391576e-56. Interior scalar bracket {s,J} on (v,theta)=(e,2e):
e=.04: 1.676655176899049e-7;
e=.02: -8.116177553889731e-9;
e=.01: -2.375534807905696e-10;
e=.005: -4.702296098866235e-12.
These are high-precision numerical evidence that this particular simple analytic extension is not exact CHM, not an analytic obstruction for all G or K. No asymptotic exponent claimed from four points. The exact boundary result is independent of the numerical control.

Next: investigate the regularized interior equation for G, possibly using K as free even boundary data. Do not conflate satisfying the exact axis conditions with solving the full scalar criterion.
