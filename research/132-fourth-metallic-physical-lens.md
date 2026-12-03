# 132. Fourth metallic class in the physical lens

2026-12-03. Continuation of 131 and 91–93. NUMERICAL: fourth-metallic rotation of the period-five physical lens island, Fourier continuation and finite residue crossings, eight validated periodic branches at common reference. PROVEN: one-step generating action and local polar canonical chart identities stated below. OPEN: continuum criticality, regularity and physical universality. No manuscript changes.

## Search and controls

Use lens map F(P,Y)=(P',Y'), t=asin(P)+Y, P'=k sin(t)-P, Y'=asin(P')-t, unit disk radius and center separation k, G=F^5. Rotation -rho=-(sqrt(5)-2) in the (P,Y) orientation. Adapt scripts/92/scan.py and curve.py, starting parent root [.74570416,-.64274621]. Follow parent down from k=1.4875 to1.46 in steps -.0005; sample 22 geometrically spaced radii [.0002,.035], 2048 G returns, reject any nonphysical step. At k=1.4765 linear magnitude .2386416247, rotation -rho bracketed between r=.010233 and .013086. At k=1.4765 find radius by Brent on [.010,.017] with 8192 returns, generate 4096-point orbit, fit Fourier modes -32..32 with phases -rho*j, use 65 collocation points. Continue N65->129, step k+.00005, 20 Newton iterations max and collocation infinity tolerance 3e-14, counterterm and phase condition as 92. Off-grid 8N points shifted by .37/(8N). At selected k refine independently N257 then513 from N129. The following are the actually measured N513 results:
|k|off-grid defect|area abs integral P dY|min other-disk margin|min flight margin|
|--:|--:|--:|--:|--:|
|1.4777|5.26246e-14|.00210744129234317|.1177589084|.0930368972|
|1.4778|3.21179e-11|.00219033029695451|.1158172316|.0913749136|
|1.47785|7.22499e-10|.00222987549470403|.1148781398|.0905707043|
|1.4779|1.53998e-8|.00226808281504141|.1139612380|.0897859280|
|1.47795|3.07979e-7|.00230493534874579|.1130657507|.0890219143|
|1.478|4.57711e-6|.00234052233743665|.1121844399|.0882746120|
At k=1.47835 N129 trial failed NaNs. High k collocation curves with large off-grid errors or counterterms are approximate, not accepted invariant circles. No proof of breakup or global twist. Source for the preliminary exploration was a local adaptation of 92/93 (not identical to previous repository scripts); numerical continuation recipe above and precise final seeds below suffice for reproducing accepted orbit calculations.

## Periodic orbits

Use same reversors as 89/92: kind2 Y=0, coordinate P; kind1 P=k sin(t)/2, coordinate t. For even n=5q use same-line half-iterate shooting; for odd n only kind2 used, endpoint on kind1. Refine using binary128 damped Newton, max40 iterations,25 halvings, scalar threshold2e-28. Check closure <1e-23, minimum separation from initial point >1e-10, physical other-disk margin and both first-hit flight inequalities at every step. Independent float64 winding from normalized parent chart by 5-step iterations, shifted from kind2 parent image 2 or kind1 image4 to parent image0. The first exploratory continuation of q1292 kind1 jumped to unrelated orbits; reject those roots, even if closure small. Repeat from independently selected root 1.48802 at k=1.477977 with .0000001 step and secant predictor. q4 was not located and not used. Positive residue crossings estimated by cubic spline interpolation in k of binary128 continuations (not exact bisection). q72->305: k=1.477983308667974, R=.1569320753, slope ratio4.23129576; q305->1292: k=1.477985821294993, R=.1843947838, slope ratio4.26914942. Reference chosen solely from the latter crossing, no fit to standard map.

At common k=1.477985821294993:
|q|kind|root|R|action W|
|--:|--:|--:|--:|--:|
|17|2|-.8763629719565631794027701212267661|-.27544768833292445|-3.353438405820999528211331870894018|
|17|2|-.8885921882197051196263220168037788|.27818041617400095|-3.353436677644782512739064647321106|
|72|1|1.488111960372786221555836478761848|.16302894128034373|-14.20293609351435489294960767146233|
|72|2|-.8764784658627016873636961293312713|-.16408297418415771|-14.20293610378345082512050204292368|
|305|2|-.876469156208719047703407635521411|-.18637356866304124|-60.16518308608073641962929095258717|
|305|2|-.8883670899592195807883725058675647|.18439478422402973|-60.16518308595664654694052177216790|
|1292|1|1.488143164292119178716746748032026|.18439478395717861|-254.8636684518012675650188697033053|
|1292|2|-.8764697343271518420310524422429334|-.18626154009018761|-254.8636684518026142028176844717592|

All 16860 one-step states of eight orbits tested for first collision inequalities, min other-disk .11195905757, min flight .08796200402, max binary128 closure1.283e-27, min separation .0001664977469; independent winding errors <8.4e-11 for expected -4,-17,-72,-305. These checks are numerical, not interval certification. No independent full reflected-vector check for this new branch yet (only geometric admissibility inequalities and winding).
Action gaps at q17,72,305,1292 respectively 1.7281762170154722672e-6,1.0269095932170894371e-8,1.2408987268876918042e-10,1.3466377988147684539e-12. Last ratio 92.147920397. Earlier ratios 168.2890323,82.7553104, so not yet asymptotic. Independently evaluate at k_ref±1e-9, using same roots as seeds; central derivative positive R at q17,72,305,1292 respectively 921.481619965,2470.92231717,11824.09845165,50478.86021657. Last derivative ratio ~4.269. Previous 108 standard-map finite-period factors Lambda=92.138221927, delta_R=4.26556049; agreement is encouraging, not a limit. For the comparison of full functions the geometric phase of the two returns must be matched; at odd q choose negative-R kind2 root and shift by F^((5q-1)/2) to kind1 symmetry on low-t ray of parent image4. For even q choose positive-R kind1 root and shift by F^(5q/2) to low-t ray. This uses the actual reversor relations F=I2 I1, not a fitted phase shift.

Reproduction: scripts/132/precise.cpp (blob ca60e5ec0c6fe5a0db16b879923ec9eb8bf4e513, identical to final executed source). GCC with libquadmath, g++ -O2 precise.cpp -lquadmath -o precise. For each table root run ./precise q kind root 1.477985821294993 1.477985821294993 1e-9, or evaluate the two neighboring parameters individually. Outputs q,kind,k,root,R,closure,disk,flight,W,sep. For crossing reproductions the first preliminary seed continuations used no secant predictor (remove x+slope*dk in solve for exact reproduction, other code identical); step5e-7 starting k=1.47795 from roots -.8763390576423694,-.8885327818143189 (17 kind2),1.4876252528767477 (72 kind1),-.8764630209718507 (72 kind2),-.8764519178081204,-.8883166742170782 (305 kind2),-.8764527372390853 (1292 kind2). The accepted retry of 1292 kind1 used the saved predictor. Cubic spline and Brent on common k range, xtol1e-15; independent point values in table, no continuum extrapolation.
