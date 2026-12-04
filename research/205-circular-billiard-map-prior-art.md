# 205. Full-text comparison of circular billiard maps: exact reduction of Jin–Zhang

2026-12-04. PROVEN local coordinate identity between Jin–Zhang's generalized lemon maps and the sine member of Klin functional family; VERIFIED numerical algebra test. Four supplied PDFs inspected (complete extracted text, relevant equations and supplied page figures). This supersedes the access limitations of 204 for these versions. No claim of exhaustive priority. No manuscript edits.

## Sources (author-supplied copies, exact SHA-256)

- Chen, Mohr, H.-K. Zhang, P. Zhang, Ergodicity of the generalized lemon billiards, Chaos 23, 043137 (2013), DOI 10.1063/1.4850815, chen2013.pdf, eb1f69caf4c7607a2c82963b21ab5a4dfd393f936d31afe84e386ab73929a6a5.
- Dullin, Richter, Wittek, A two-parameter study of the extent of chaos in a billiard system, Chaos 6, 43–58 (1996), DOI 10.1063/1.166156, dullin1996.pdf, 5816aeaa8b934cac3a3b9e7298ff66e411d235523d1502363d11cc829bc9fb53.
- Correia, H.-K. Zhang, Stability and ergodicity of moon billiards, Chaos 25, 083110 (2015), DOI 10.1063/1.4928594, correia2015.pdf, 3130eaae240da9463f26ebee934f847e0e745115f9a91449bcb9b741056d3275.
- X. Jin, P. Zhang, Homoclinic and heteroclinic intersections for lemon billiards, arXiv:2203.06477v2 (22 Feb 2024), journal DOI 10.1016/j.aim.2024.109588; supplied preprint, not publisher version, 2203.06477v2.pdf, 5672c536955de6c71eeb36259224e09611b800981d8c345a4513952ea3b17d0a.

No publisher PDF bytes redistributed in repository: rights for public redistribution not established. Preprint linked rather than copied; exact supplied version identified above.

## Comparison

Chen et al.: §II, 043137-3, Eq. (1), arc-length s and angle phi from inward normal, invariant cos(phi) ds dphi, derivative DT. Prop. II.1–2: central two-hit trace and nonresonant stability; §III Prop. III.1 exact parabolic four-hit families at B=R or B=1. Not novelty of those families or central resonance angles. No explicit Klin functional representation identified.

Dullin et al.: §II p44, Fig.2, their moon has five arcs, not generally D1 minus D2; lemon equal-radius subfamily d_L=half normalized center separation (Eq.8). §III pp46–47, Eq.15 uses (s,p_parallel), Eq.16–19 decomposes into two involutions via time reversal and spatial symmetries. §V studies tangent matrices, residues; p56 Eq.56–58 period-six bifurcation at d_L=3/4, i.e. separation b=1.5 for unit radii. Involution principle and resonance not new. No explicit Klin functional map identified.

Correia–Zhang: §I p083110-1 standard (s,theta), theta from tangent, sin(theta) ds dtheta. §II p083110-3 Eqs.1–2: derivative in boundary position/angle and tangent direction/angle. Prop.II.1 p083110-4: tr DT²=4(1-B/R)(1+B)-2. With B=D, R=eta, this is exactly the central trace of Klin (185–186); setting it equal to -1 yields D0=(eta-1+sqrt((eta-1)^2+3eta))/2. This resonance curve follows directly from known trace, not an independent novelty claim. Fig.5 p083110-5 shows rich equal-radius island structures, text p083110-4 mentions loss of a six-period elliptic orbit as B decreases. §III uses Jacobi fields and shear factorization of the DERIVATIVE, Eq.3, not the exact nonlinear K^-1 D K line map. No calculation of quartic cancellation at equal radii, sextic coefficient, weighted unfolding, area ratios or exact action equality found in supplied text. This is targeted reading, not a proof those results are absent elsewhere.

Jin–Zhang: §2.5 p7 establishes central nonlinear stability near b=1.5, §3 exact six-period orbits and traces, §7 local uniqueness and crossing homoclinic/heteroclinic intersections for b in (1.5,1.5+delta0) except possibly discrete subset; positive topological entropy. Strong direct prior work on lemon resonance. §6 pp27–31 explicitly uses oriented distances l=d_l,r=d_r from centers to line, invariant r at reflection on left arc. Eqs.6.3,6.5 are exact nonlinear reflection maps L_b,R_b. They describe physical versus generalized domains (Remark 6.2) and involutions/symmetries (Prop.6.3, p31). Thus oriented-line method, circle-center distances and exact nonlinear reflection in them are prior art, even if Klin's independent construction is older in private notes. No priority claim based on private dates.

## Exact reduction of Eq.6.3

For unit radii and center distance b>0 set x=asin((l-r)/b), p=r. On a regular neighborhood of zero with |x|<pi/2, |p|<1, |x+2asin p|<pi/2 and output |p'|<1, trigonometric addition reduces the exact Eq.6.3 to
l'=p-b sin(x+2asin p), r'=p.
Jin–Zhang p31 explicitly give h(l,r)=(-r,-l) and L_b h=h R_b. Let F=h L_b, the one-collision map reduced by reflection across the perpendicular bisector; F²=R_b L_b. Take
C(l,r)=(p,q), p=r, q=x+2asin p.
Inverse r=p, l=p+b sin(q-2asin p).
Under F, (l_new,r_new)=(-p,-l'), hence p_new=b sin q-p, x_new=-q by the regular arcsin branch. Consequently
C F C^-1(p,q)=(b sin q-p, 2asin(b sin q-p)-q).
Exactly Klin 03/65/174 at f=sin and k=b. For the physical incoming left-going branch direction beta=pi+x, r=n dot (position-C_r). At unit speed canonical line form d beta wedge d(-r)=dp wedge dx=dp wedge dq; C is canonical with this form. In (l,r) coordinates the signed form is dr wedge dl/sqrt(b²-(l-r)²). This identifies the physical form locally, not a global symplectic chart. The map is equivalent only on compatible regular alternating arcs; first-hit and singularity boundaries still need explicit branch selection as in 01 and Jin–Zhang Remark6.2. For algebraic maps outside b in (1.5,2), same identity where defined but no claim Jin–Zhang studied that range.

Analytic proof uses sin addition and inverse principal branch, no numerical assumptions. Independent float64 check of 125 deterministic (b,p,q) tuples from b=(.7,1,1.5,1.56,1.8), p=(-.2,-.1,0,.1,.2), q=(-.25,-.1,0,.1,.25). Compute l,r from inverse C, l' by radical Eq.6.3, then h and C, compare with functional map. Max absolute component difference 4.440892098500626e-16. This is algebraic test only, no physical ray audit. Script stored next to note.

## Novelty consequences

Do not claim first exact nonlinear map of lemon, first oriented-line coordinates or first decomposition into involutions. Explicit canonical simplification into a common functional family with gravitational wedge, extension of line kick-drift-kick form to signed curvature (moon, unequal circles), physical branch treatment and cross-model synthesis remain plausible distinct contributions, subject to earlier annular billiard literature. For moon, Correia–Zhang used different coordinates and derivative factorization, but equivalent dynamics and central trace already known. A change of coordinates alone is not sufficient for novelty; show how it enables new derivations and cross-system constructions. No claim full Jin–Zhang dynamical theorem follows automatically from local conjugacy; their domain and topological arguments still matter. No claim entire article is new.

Further targeted prior-art task: Saito et al. (1982), nonconcentric annular billiard; Hentschel–Richter (2002), Phys.Rev.E 66,056207; related annular maps in references 1,8,19,20,22,25,28 of Correia–Zhang. Determine whether explicit angle/impact-parameter maps and signed-curvature generalization already occur. No further external search in this checkpoint. This note resolves the four supplied sources, not all annular billiard prior art.
