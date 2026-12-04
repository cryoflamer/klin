# 244. Mixed invariants of both involutions: removal of the first seventh-degree compatibility condition

2026-12-05. PROVEN exact invariant ansatz; finite-order simultaneous canonical normalization through coordinate degree 7 for the critical golden magnetic lens. VERIFIED exact rational polynomial calculation (SymPy 1.14.0). OPEN exact analytic simultaneous normalization, convergence, strict one-function CHM. Continuation 243; this is a finite compatibility test for the original pair of involutions, not a new high-order fit of the physical map.

## Exact invariant charts

R=D=1, rho=sqrt(3)/2, h=1/sqrt(2). Use X=1/2+x, Y=h(y-1) and normalized area dx wedge dy (physical area h dx wedge dy). I_A(x,y)=(-x,y). Set s=X²+Y², S=s-3/4=x-y+x²+y²/2, A=(1+S)/2, B=h sqrt(1+S-S²/2). Near the central point B>0. I_B in complex u=X+iY is exp(-2i delta) conj(u), with cos delta=A/sqrt(s), sin delta=B/sqrt(s). Thus s is invariant and Im(exp(i delta)u) changes sign. The exact coordinates
v=-S,
w=(4/3)(B X/h + A(y-1))
satisfy I_B(v,w)=(v,-w), with linear parts v=y-x, w=x+y. They are locally independent (nonzero determinant). Therefore the general analytic invariant ansatz is p=P(y,x²), q=Q(v,w²), and their exact simultaneous canonical condition is det D(p,q)=1. We fix linear normalization p=y+O(2), q=v+O(2); this chooses one allowed linear scaling/orientation. Exact equality would give the two additive involutions of GHM automatically by anti-symplecticity. In physical unnormalized area use hp,q instead.

## Finite compatibility test

Write p=y+sum p_n, q=v+sum q_n with p_n homogeneous of degree n in x,y and even in x, q_n homogeneous of degree n in exact v,w and even in w. At degree n-1 in the Jacobian the new unknown terms act by L_n=p_{n,x}+p_{n,y}-partial_x(q_n^lin), where q_n^lin is evaluated at v=y-x,w=x+y. Lower-degree terms supply the known right side. For n=2,3,4,5,6,7 the ranks are 2,3,4,5,6,6; at n=7 there are 8 unknowns and 7 equations, rank 6. In coefficient ordering x^i y^(6-i), i=0..6, a left null vector is (0,5/2,-1,-3/4,1,0,0). Setting the free parameters to zero in the rational Gauss-Jordan solution at previous orders gives compatibility residual -7/4 (left null vector applied to RHS). Crucially, this is NOT an obstruction to all mixed invariants. Preserve the free coefficient t of v²w⁴ at order 6 (the other free coefficient at order 6 and the earlier free coefficients zero). The residual becomes -7/4+16t. The dependence is affine because order-6 changes cannot multiply each other in degree 6 of the determinant, and lower orders are fixed. Hence t=7/64 cancels the compatibility condition exactly. The order-7 system is then solvable.

## Explicit reproducible pair

In the following table each row n lists coefficients in increasing even exponent i=0,2,..., for p_n=sum a_i x^i y^(n-i), q_n=sum b_i w^i v^(n-i). Use exact v,w, not truncated substitutes when asserting the invariance.

| n | a_i | b_i |
|---|---|---|
| 2 | 0,-1 | 0,0 |
| 3 | -1/6,-1/2 | 1/6,0 |
| 4 | 1/16,1/8,1/16 | 1/16,0,0 |
| 5 | -1/480,-7/48,-17/96 | 3/32,1/24,0 |
| 6 | 7/640,-95/384,7/384,499/1920 | 53/640,109/576,7/64,0 |
| 7 | -3749/26880,4987/3840,-1405/768,2299/1280 | 827/8960,3599/5760,0,0 |

p and q themselves are exactly invariant under their respective original involutions. Their Jacobian is 1+O(||(x,y)||^7), i.e. through degree 6 inclusive; the coordinate jets are of degree 7. They are genuine local analytic coordinates by inverse function theorem, not exactly canonical. A local exact Darboux correction can preserve p: in these coordinates let dx wedge dy = mu(p,q) dp wedge dq, mu=1+O(7), and set q_c=integral_0^q mu(p,u)du. Then dp wedge dq_c=dx wedge dy, q_c=q+O(8). I_A remains exactly an additive reflection of q_c by anti-symplecticity, and I_B preserves q_c modulo O(8), so its p component is an additive reflection modulo O(8) by anti-symplecticity (or use the formal canonical jet). This does not prove I_B invariance of the corrected q_c exactly. No claim that the two functions obey the additional one-function CHM constraint. This calculation differs from 223: it preserves the two original geometric reversors to the indicated order and permits two independent scalar functions, without fitting the sector correction or fixing the earlier candidate f.

## Control and scope

python research/scripts/244-magnetic-mixed-invariants.py, SymPy 1.14.0, QQ, truncated bivariate rational polynomial operations. Executed locally. Exact ranks and Jacobian check; degree-7 compatibility residual at t=-1/8,0,1/8 equals -15/4,-7/4,1/4 respectively; at 7/64 the system is solved and the truncated determinant through degree 6 is exactly 1. No floating-point orbit tracing and no convergence proof. The construction stops at the first compatibility condition; no claim of all-order solvability. No manuscript or issue changes.

Next: use the exact nonlinear invariant-coordinate equation with mixed dependence, not a fixed radial or height invariant. Investigate whether the observed freedom has an analytic geometric interpretation permitting a convergent solution; avoid an indefinite sequence of jet fits. If necessary test a finite higher compatibility condition separately.