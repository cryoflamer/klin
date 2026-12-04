# 185. Exact degenerate 1:3 resonance of the equal-radius crescent

2026-12-04. PROVEN local analytic asymptotics by Taylor algebra over Q(sqrt(3)), implicit function theorem and symplectic determinant identity. VERIFIED independent 100-decimal calculation. Continues 184. No claim of novelty, global conjugacy, nonlinear stability, or full quantum normal form. No manuscript changes.

## Exact local map and weighted jet

Use the centered physical unit-radius circular branches of 182/184, first focusing then dispersing. Each step: b=y-D sin(x)/2, X=x+h_i asin(b), Y=b-D sin(X)/2, h_1=-2,h_2=2. Let F=M2 M1, D0=sqrt(3)/2, d=D-D0. F is odd and area-preserving on the natural analytic branches near the central alternating normal orbit. At D0 the linear map is L=[[-sqrt(3)-1/2,2sqrt(3)],[-5sqrt(3)/8,-1/2+sqrt(3)]], L^3=Id. Assign weights 1 to x,y and 4 to d. Compose the six steps using sin and asin through fifth degree, with exact arithmetic and truncation after every operation. The cubic jet of F^3-id vanishes identically (not merely on a special orbit). The weighted fifth-degree linear detuning term is d*(-24x+48y,-15x+24y).

Canonical variables Q=x/2, P=2y-x, determinant one. The fifth-degree field is Hamiltonian with convention X_H=(H_P,-H_Q). In these variables the entire weighted leading generator is
H=6 d (Q^2+P^2)+(3 sqrt(3)/128)[Im(Q+iP)^6-3(Q^2+P^2)^3].
In polar coordinates of Q,P this is 6 d rho^2+(3 sqrt(3)/128) rho^6(sin(6 theta)-3). F^3=id+X_H+terms of weighted degree >=7, locally analytic. This is the leading jet, not an exact autonomous Hamiltonian or a convergent logarithm. For d=0 the sextic form is negative definite away from the origin. Sixfold angular structure of the leading Hamiltonian follows from the threefold linear resonance and inversion, but vanishing of the allowed quartic Hamiltonian is an additional special cancellation. No proof here of nonlinear stability at d=0.

## Symmetric period-three branch: analytic existence and coefficients

Denote a=x at Fix J1, r=|a| (not rho in the normalized Q,P plane). As in 184, z=(a,(1+D/2) sin a), w=F^2 z. J2 fixed condition is E(a,d)=w_y+(D/2-1)sin(w_x)=0, equivalent locally to the arcsine shooting condition. If z in Fix J1 and F^2z in Fix J2, F^3z=z. E is odd analytic in a. Taylor algebra gives E=6 d a-(27/16+63 sqrt(3)/64)a^5+weighted degree >=7; more precisely E/a is analytic even in a, derivative in d at a=d=0 equals 6, constant and a^2 terms zero. IFT therefore gives an analytic even d(a), d(0)=0, with
d(a)=c4 a^4+O(a^6), c4=(36+21sqrt(3))/128=.565414585616768931.
Because L has no eigenvalue 1, Fz-z has nonzero linear term for nonzero a, so minimal period3 for sufficiently small a. Physical first-hit branch remains alternating near the regular central orbit by openness (central flight D0 positive and strictly separated from corners/grazing); sufficiently small a is a physical six-collision orbit. No bound on size of this neighborhood is claimed.

At fixed D=D0+d(a), differentiate F^3 with respect to the two phase variables (NOT along varying D). On the above orbit:
D_zF^3=Id+a^4 C+O(a^6),
C=[[1647/64+1917sqrt(3)/128, -495sqrt(3)/16-1701/32],[7695/512+2241sqrt(3)/256,-1647/64-1917sqrt(3)/128]].
By exact area preservation det(D_zF^3-Id)=2-tr(D_zF^3), so the trace defect is det(C)a^8+O(a^10), no need to explicitly compute eighth-degree trace terms. det(C)=(70713+40824sqrt(3))/256=552.430633469499401>0. Thus sufficiently small nonzero branch orbits are rigorously linearly elliptic. The eigenangle is sqrt(det C) r^4+O(r^6), not nonlinear Lyapunov stability. Coefficients depend on coordinate a; do not claim universal numbers.

## Independent tests and unequal-radius control

derive.py exact SymPy1.14.0 QQ algebraic-field ring expansion, asserts vanishing cubic, branch c4, determinant, Hamiltonian and L^3. Normalized H6 check uses coefficients printed by the same exact derivation, not a new fit. For R1=1,R2=2, D0=(1+sqrt(7))/2, resonant trace -1 from 11, use the same sine kick and h_i asin(b/R_i). Cubic jet is nonzero: in first component its y^3 coefficient is 7/4. Thus the equal-radius cancellation is NOT generic to all crescents. Does not establish iff equality of radii, nor classification of the unequal-radius branch. The unequal-radius choice satisfies strict circle intersection and positive normal flight.

check.py separate direct composition and tangent products in mpmath1.3.0, 100 decimals, no jet used to solve beyond initial bracket d in [0,a^4]. Three new amplitudes r=.001,.0001,.00001, root tolerance1e-95. Relative deviations from exact c4 are 1.94936467e-6,1.94935880e-8,1.94935874e-10; from exact det C 1.04298846e-5,1.04298072e-7,1.04298064e-9. All closure below2e-104, determinant error<=1.01e-100. Decimal records in check.txt, exact source and stdout preserved. Numerical checks of local map, no independent new geometric tracing; previous physical endpoint in 184 and analytic local regularity above. No random seeds. Python version in runtime not recorded here; exact dependencies SymPy1.14.0 and mpmath1.3.0. Reproduce: cd research/scripts/185; python derive.py; python check.py. Outputs should match derive.txt and check.txt (decimal formatting/roundoff may differ across versions).

Next optional finite research: derive the cubic coefficient as a function of radius ratio, characterize unfolding of this degenerate resonance, compare to the golden wedge and quantize the leading sextic generator only with separate physical operator caveats. Current requested explanation complete. 
