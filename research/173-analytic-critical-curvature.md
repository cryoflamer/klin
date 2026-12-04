# 173. Analytic curvature of finite critical-crossing curves

2026-12-04. PROVEN finite-branch derivative formulas under nonsingular reflection-reduced stationarity and nonzero crossing slope. NUMERICAL independent evaluation without fitting finite-amplitude crossings. Generalization to functional billiard action, not yet a physical deformed billiard experiment. No manuscript edits or limiting critical curve proof.

## Standard map

Let omega=2pi, x_i=i p/q+u_i mod 1, kick V'(x)=K sin(omega x)/omega + a sin(2 omega x)/(2 omega). At a=0, directional parameter path (K,a)=(K0+c e,d e). Write H=Delta-K0 cos(omega x_i) on reflection-reduced subspace. Differentiation yields
H u'=(c sin(omega x)+d sin(2 omega x)/2)/omega,
H u''=-K0 omega sin(omega x)(u')²+2(c cos(omega x)+d cos(2 omega x))u'.
The same tridiagonal matrix is used twice. For v_i=V''(x_i),
v'=c cos(omega x)+d cos(2 omega x)-K0 omega sin(omega x)u',
v''=-K0 omega² cos(omega x)(u')²-K0 omega sin(omega x)u''-2 omega(c sin(omega x)+2d sin(2 omega x))u'.
With M=[[1+v,1],[v,1]], Jnew=M J, J'new=M J'+M' J, J''new=M J''+2M' J'+M'' J. R=(2-tr J)/4. For F=R_Q-R_q, C=-F_a/F_K, B=-D²F[(C,1),(C,1)]/(2 F_K). Then K=K0+C a+B a²+O(a³) if exact base crossing and C³ regularity. Here base K0 inherited from approximate finite crossings 172.

## Actual experiment

Run curvature.py using byte-identical local 168 finite.py and 172 cross.py, OPENBLAS_NUM_THREADS=1, float64 orbit and tangent solves, longdouble products. Reconstruct all base orbits from continuation. No finite-amplitude samples used to obtain C,B. Full log curvature.log preserved as text. Max residual of tangent equations <=2.48e-15. This does not certify derivative forward accuracy.
|q,Q|C|B|
|--|--:|--:|
|72,1292|1.9877853136545924|2.0143113365135883|
|305,5473|1.987795562444377|2.014255458824827|
|1292,23184|1.9877950342058543|2.01425833711949|
Prior fitted B2.0142839063375106 agrees within relative1.42e-5 across three pairs. Actual nonlinear F at predicted parameters, a=+/- .001, longest pair: linear -.00997417437362566,-.00994440987250067; quadratic +1.5049377201509229e-5,-1.630976252736671e-5. Improvement factors 663,610; no new fit. FD independent orbit check at h=.0001 relative errors of directional second derivative 3.338e-5,.01464,.03950; at h=.00001 .00573,1.577,.204. Thus cancellation and long-period numerical noise severe; no claim of all displayed digits as accurate, or high precision independent validation of last B. The finite-amplitude nonlinear test and consistency of three pairs support result. At a=.0001 last-pair quadratic F~-2.50e-6 partly noise. Baseline last F9.07e-8. No exact critical K claimed.

## General action formulation for functional billiards

For F_(f,k) of 89/135, let Phi'=f, t=f^-1(P)+Y. Exact local type-I action L(t,z)=2 Phi((t+z)/2)-k Phi(t), so L_z=f((t+z)/2)=P', L_t=P'-k f(t)=-P. Requires selected invertible branch and f'((t+z)/2) nonzero; canonical form dt wedge dP. Includes lens f=sin and wedge f=t+t²/2. For any specified smooth physical family f_a,k(a) or more general regular action L(t,z;k,a), form periodic W=sum L, stationary equations W_z=0 (z here vector of all orbit coordinates). On nonsingular branch or symmetry-reduced coordinates with regular constraints, H=W_zz, z'=-H^-1 W_z e, z''=-H^-1(W_z ee+2 W_zz e z'+W_zzz[z',z']), where e denotes fixed parameter direction (C,1), subscripts e derivatives at fixed orbit. For full parameter path with k'' add W_zk k''. Differentiate monodromy as above using local Jacobian from action Hessians (mixed derivative nonzero). F=R_Q-R_q and the identical implicit C,B formulas hold. In lens/wedge the nonlinear kick and kinetic parts both depend on f; cannot simply reuse standard-map derivatives or coefficients. Changing f is a deformation of the functional family, not necessarily a realization by a circular lens or straight gravitational wedge; an independent physical parameter, e.g. wall angles for nonsymmetric wedge, needs its own exact map and admissibility check. No physical transfer numerical experiment yet. Next finite task if desired: choose an actual two-parameter physical family or explicitly labeled functional deformation and evaluate these derivatives at its own finite critical crossing, without imposing standard-map curvature. No claim of universal B, which is parameterization dependent.
