# 184. Symmetry-guided continuation of the six-collision satellite

2026-12-04. NUMERICAL continuation and fold diagnostic following 182–183; exact conditional involution reduction. No manuscript changes, no claim of global conjugacy or physical intermediate geometry.

## Fixed-detuning fold

Using the exact analytic derivative of each centered shear, solve F^3(z)-z=0, tr D F^3(z)-2=0 at fixed central trace -1.01 as in 183. Root (x,y,s)=(-.07094431396372192,.010874639955481762,.0957646220651352), residual components (-6.939e-17,-4.857e-17,0). Singular values of D F^3-I = .0968472653,2.611e-15. Unit left/right null vectors from SVD; numerical transversality l·partial_s(F^3-id)=.07113260110386281 (including kdet(s)), curvature l·D_z²(F^3-id)[v,v]=.5343416223769203, central differences step1e-4. Signs depend on choice of null vectors. These support a nondegenerate fold (saddle-center) on that path, not interval-certified proof. Exploratory direct fixed-x two-variable solves jump branches at s=.22,.805; reject them as continuous connection despite small residuals. Preserve their data in fixedx.json and fold.log.

## Exact involution reduction and alternative path

Centered reflection R(x,y)=(-x,y), individual maps M_i satisfy R M_i R=M_i^-1 on compatible regular domains. J1=R M1, J2=M2 R involutions, F=J2 J1. Fixed set of J1 given H1(y+G1(x))=-2x; fixed set of J2 by H2(y+G2(-x))=2x. If z in Fix J1 and F²z in Fix J2, then J2 F² z=F^-2 J2 z=F^-1 z=F²z; hence F³z=z. Nonzero separation Fz-z ensures minimal period3. This replaces two equations by a scalar equation in k after fixing x. At s=0, cyclically shift the 183 root twice to the J1 symmetry point x=-.0026677192409799797, y=-.008986485045471183. For each s set y=H1^-1(-2x)-G1(x), w=F²z and solve H2(w_y+G2(-w_x))-2w_x=0 in k. The x coordinate is kept fixed, not the central detuning or satellite trace. Bracket inversion [-.5,.5], Brent xtol1e-15; scipy root warm start. Reject closure >1e-11, separation <1e-5, k step>.01, or scalar derivative magnitude <1e-5 (central difference dk=1e-5). 501 accepted s values 0:.002:1. Max closure4.75947712e-16, min separation .005035231030433863, max k step .0018007092779545042, max y step3.5686903721647914e-5, min abs scalar derivative .027771103142983086. k ranges [.8159889953249717,1]. Central trace ranges [-1.01,-.9922435738365887]. This is a regular sampled continuation in the constrained symmetry equation, not a validated global existence theorem. Satellite trace ranges approximately [1.99999986,2.00090315], dips below 2 near s=.132–.136; therefore do NOT claim path avoids all degeneracies or preserves hyperbolicity. No certification of all crossings along path.

## Physical endpoint

At s=1, scaling both circular kick functions by k is exactly absorbed into physical center separation D_eff=k D (radii unchanged), not a modified reflection. From final row k=.998337488492595, D_eff=.8660254038130757, z=(-.0026677192409799797,-.0038228710230534197). Update centers accordingly; direct first-hit circle ray trace all six collisions in alternating order, max map discrepancy8.101158632811689e-16, closure8.588020090417629e-16, min flight .8660139029997387. Initial physical wedge audit inherited from 183 (same orbit, cyclic shift). This is a genuine noncentral six-collision physical crescent orbit, but geometry is slightly retuned from original target D=.8674675786448736. Full global branch domains, self-returns and critical universality remain open.

## Endpoint near-degeneracy: independent high precision

The s=1 exact sine/arcsine maps evaluated with mpmath 70 decimal digits, analytic derivative, scalar symmetry shooting with physical D as unknown. For the same fixed x, D=.866025403813076042248701471810659340202852821868786558681719, D-sqrt(3)/2=2.8637395484978301e-11, tr D F³-2=-1.4171993970288097e-18, closure8.548452081e-73, determinant error9.056e-72. Hence numerically elliptic (not exactly parabolic), despite float64 ambiguity. This is not a rigorous bound nor nonlinear stability. Test at independently selected symmetry-coordinate amplitudes x=-.01,-.02,-.04,-.08, solve D separately, no fit to exponent:
|abs(x)| (D-sqrt(3)/2)/x^4 | (2-tr D F³)/x^8 |
|--:|--:|--:|
|.00266771924|.56542243|552.47164|
|.01|.56552484|553.00724|
|.02|.56585600|554.74227|
|.04|.56718674|561.76126|
|.08|.57260920|591.15429|
Evidence for quartic detuning and eighth-order trace defect in this coordinate, not analytic asymptotics or universal constants. Larger amplitude roots have not been separately ray audited; no claim they are physical beyond regular map formula. Could reflect additional degeneracy of equal-radius crescent; derive local normal form to test rather than assert. Stronger claim of continuous nonlinear equivalence not established.

## Reproduction and preservation

Python3.13.5 NumPy2.3.5 SciPy1.17.0 mpmath1.3.0. Restore exact archive via checkpoints/184/manifest.json; copy unchanged bridge.py and satellite.py and satellite.json from 182/183 into extraction directory. Run OPENBLAS_NUM_THREADS=1 python continue184.py > fold.log; OPENBLAS_NUM_THREADS=1 python symmetric.py > symmetric.log; python endpoint_mp.py > endpoint_mp.log. Exact scripts, accepted 501 rows, rejected exploratory data, high-precision decimal strings and logs preserved. Rematerialized archive, all nine members byte-identical, accepted shape501x9 and finite, endpoint records parsed Decimal and finite. Next finite task if desired: analytic origin of crescent quartic detuning/eighth-order stability defect, compare unequal radii; no further refinement of completed path required.
