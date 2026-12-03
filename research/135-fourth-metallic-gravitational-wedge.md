# 135. Fourth metallic invariant curve in the physical gravitational wedge

2026-12-03. Continuation of 134, 91. NUMERICAL: central fourth-metallic invariant-curve continuation with positive physical margins. OPEN: true critical parameter, periodic orbit scaling, universality. No manuscript changes.

Use exact symmetric reduced alternating-wall map from papers/01-gravitational-wedge/en/main.tex, eqs nonlinear-coordinates and exact-local-map. Canonical P=xi+xi²/2, Y=eta, t=sqrt(1+2P)-1+Y; P'=k(t+t²/2)-P, Y'=sqrt(1+2P')-1-t. k=c²-c, c=cos(2alpha), alpha in (pi/4,pi/2). Each reduced step represents a physical collision with mirror identification, not a return to the original wall. Rotation -rho with rho=sqrt(5)-2; central linear frequency magnitude acos(k-1)/(2pi), target linear k=1.0874257247169605. Independent physical margins: d*=2/(2-c), d=d*(1+2P), v_t=-sqrt(d*)Y tan(alpha), height h=1-(d+v_t²)/2, v_x=v_t cos(alpha)-sqrt(d)sin(alpha), v_y=v_t sin(alpha)+sqrt(d)cos(alpha). Same-wall time T1=2sqrt(d)/cos(alpha); other-wall time T2=[b+sqrt(b²+4cos²(alpha)h)]/cos(alpha), b=sin(alpha)v_x+cos(alpha)v_y. Require h>0, min(T2,T1-T2)>0, -v_x>0. Reject negative radicands.

Scan 34 k values .92 through1.25, 34 radii .002 to .65 geometrically spaced in determinant-one linear elliptic metric, 1024 reduced steps, reject physically invalid samples. For k=1.09 the target is bracketed; radius from Brent using8192 steps on [.002,.2] is .10805794890256146. Fit 65 Fourier coefficients to4096-point trajectory using phase -rho*j, Newton collocation N65,129 with phase constraint and scalar normal counterterm, max20 iterations, residual tol2e-13. Continue k by .002. Independently test 8N shifted nodes (shift .37/(8N)), report max invariance defect and physical margins. N129 continuation fails Newton at1.178; refine selected points N257,513. Continue N513 by .00025 from1.176 to1.182. All tested samples on these curves physical; increasingly inaccurate collocation approximations not accepted invariant curves.
|k|N|off-grid defect|area abs integral P dY|min height|min flight margin|min -vx|
|--:|--:|--:|--:|--:|--:|--:|
|1.166|513|3.44169e-15|.5559270659205781|.1701991421|.1134381240|.1560712227|
|1.170|513|9.89847e-13|.5735472272119236|.1576107047|.1039230927|.1422848893|
|1.172|513|3.49098e-11|.5822591423223696|.1513901547|.0993089596|.1354820051|
|1.174|513|2.08215e-9|.5909163101962447|.1451960794|.0947856102|.1287171731|
|1.176|513|3.56618e-8|.5995269587964126|.1389815538|.0903474093|.1219694209|
|1.178|513|2.00946e-7|.6080988804976576|.1327077701|.0859602100|.1152125239|
|1.180|513|1.85652e-6|.6166366849696248|.1263758037|.0814545231|.1084121101|
|1.182|513|1.73603e-5|.6251342777071378|.1200087139|.0769387081|.1015165933|
This is promising because loss of off-grid accuracy occurs away from sampled vertex and same-wall thresholds, unlike silver continuation of 91. Not a proof of breakup, not a bracket on critical k. Need periodic residues and high-resolution comparisons. No satellite search necessary yet.

Reproduction: local /tmp/klin135, NumPy2.3.5 SciPy1.17.0 Numba0.65.1, float64, deterministic. search.py blob40239f64849a1378bd7951805bafc2bbb669a1f9, curve.py blob1cb5faa7dcad862e982dfc2e8bd249a06ef29633, exact executed hashes. Run OPENBLAS_NUM_THREADS=1 python search.py; python curve.py with same environment. For refinement from curve import *, for k in [1.166,1.17,1.172,1.174,1.176] call z=curve(k,257,np.load('c%.6f.npy'%k)); z=curve(k,513,z); np.save('fine%.6f.npy'%k,z). Load fine1.176000.npy; for k in np.arange(1.17625,1.18201,.00025) call z=curve(k,513,z); np.save('fine%.6f.npy'%k,z). No interval certification.


## First periodic orbit and scaling test

Reversors in (P,Y): I2(P,Y)=(P,-Y); I1 preserves t=sqrt(1+2P)-1+Y, sends P to k(t+t²/2)-P. F=I2 I1. Kind2 symmetry Y=0, root P; kind1 symmetry P=k(t+t²/2)/2, root t. For odd period use kind2 to kind1 half orbit; for even same symmetry at half period. Numerical roots from the 513 curve at k=1.180 and1.182, 32768 interpolation points, intersect symmetry lines. The q4 kind2 root is the central fixed point (reject); q5473 coarse roots not accepted. Use binary128 damped scalar Newton (max40,25 halvings, target2e-29), propagate exact analytic Jacobian, accept full closure<1e-23, min separation>1e-10, winding error<1e-20 and positive physical margins throughout. Continue positive roots at k=1.180 through1.182 (step .00005 for q17,72,305, .00001 for1292), and negative roots to1.18138 (step .00001). Use secant predictor. Initial seeds below.

The one-step type-I generating function in t,P is exact:
L(t,z)=(t+z)^2/4+(t+z)^3/24-k(t²/2+t³/6).
Since t+z=2(sqrt(1+2P')-1), L_z=P', L_t=P'-k(t+t²/2)=-P. Also dt wedge dP=dY wedge dP. Thus W=sum L over the reduced periodic orbit is the canonical action in this normalization (not an absolute dimensional physical action). The action differences of two q-orbits are gauge invariant under a common exact endpoint gauge. Do not interpret them as proved turnstile flux.

Using cubic spline interpolation of positive residues, crossings q72→305 at k=1.1814409671791195, R=.19716496586893362, slope ratio4.282733671194061; q305→1292 at k_ref=1.1813714997082354, R≈.17560437, slope ratio4.263433990237029. Re-evaluate both roots at k_ref independently; mismatch -1.72945104e-8. Finite-period crossing, no critical bracket. At k_ref alpha=67.06941781950952 degrees, wedge opening=45.86116436098095 degrees. No standard-map values used to determine k_ref.

|q|kind|root|R|W|
|--:|--:|--:|--:|--:|
|17|2|-.357369360522739248048745701718609|.12679169442187459563|-.09615919845761384938772117629837138|
|17|2|.5119663357275047309871819383472391|-.12585642087046571496|-.09609592859816904242092419323063746|
|72|2|-.3587839003326608423059839267014963|.19190487165614718516|-.4434884208876357059502775403931942|
|72|1|.6691519893237438587434978172471127|-.19423874405282834591|-.4434874968631337545415131342590414|
|305|2|-.3587394145525121562860057745815801|.17560438865803025834|-1.870015826319929522236274479755452|
|305|2|.513732083501324336486827845565959|-.17726829153353168332|-1.87001581706245819315793226824311|
|1292|2|-.3587407076887868872985329999064385|.17560437136351986316|-7.923550498675036110443528389967851|
|1292|1|.668760514965931038381086311312088|-.17733912776347429021|-7.923550498574602305072562327556103|

Max binary128 closure8.16e-29, minimum separation .0003262970, all winding errors <4e-29. Independent float64 ballistic audit of 3372 reduced collision states (2*(17+72+305+1292)): compute first-hit time to opposite wall and actual collision position, velocity reflection about inner normal, reconstruct P',Y' and compare with map. Max component/position normal residual2.220446049250313e-15; min physical height .12171316758606487, min first-flight margin .07813033549762465, min -vx .10339445152199733. Winding errors <1.1e-11 in float64. For odd q the full physical orbit on the original wall requires 2q collisions, because q is the period of the mirrored reduced map; all q reported here are reduced periods, not full-return periods.

Action gaps by Decimal subtraction:
|q|abs(W_pos-W_neg)|ratio from previous|
|--:|--:|--:|
|17|6.326985944480696679698306773392e-5|—|
|72|9.240245019514087644061341528e-7|68.4720581664|
|305|9.257471329078342211512342e-9|99.8139199253|
|1292|1.00433805370966062411748e-10|92.1748538242|
Central finite difference at k_ref±1e-8 for positive R gives R_k=292.8545823235342694 (q305),1248.567701824617812 (q1292); ratio4.263439185135403. Compare finite-period standard-map estimates 108 Lambda92.138221927, delta_R4.26556049; relative discrepancies +.03976% and -.04973%. This is independent evidence of metallic scaling in a physically admissible gravitational wedge, not proof of the critical limit or equality of full normalized functions. No full canonical return pair has yet been computed for the wedge.

Reproduction: /tmp/klin135, GCC/libquadmath binary128. roots.py blob a91e717915abe0a125a7fe05a894a58e44eef84f, precise.cpp e0ab790278d42bba3d6c1e4e1deae822e7e7c2af, audit.py f0f16eb136b7851d521d4e30e6bd2ff24492f63d, exact executed source readback. OPENBLAS_NUM_THREADS=1 python roots.py 1.180000 (and1.182000); g++ -O2 precise.cpp -lquadmath -o precise. For positive continuations ./precise p q kind root 1.180 1.182 step, with p,q,kind,root,step respectively (4,17,2,-.35580971473469614,.00005), (17,72,2,-.3572593354618724,.00005), (72,305,2,-.3572134719394044,.00005), (305,1292,2,-.3572150887047409,.00001). Negative continuations 1.180 1.18138 .00001 with roots (17,2,.5092337990114555),(72,1,.6653526301858133),(305,2,.5111630503874426),(1292,1,.66488807087552). Output p,q,kind,k,root,R,closure,height,flight,-vx,W,sep,winding. Use scipy CubicSpline on k/R and Brent on differences in [1.180,1.182]; then run each table root at k_ref (set k0=k1=k_ref, step1e-8), save f<q>p.log or f<q>n.log. Run python audit.py. Central difference from q305 and1292 positive table roots at k_ref±1e-8. No manuscript changes or literature priority claim.


## Higher-period continuation: q5473 and q23184

After the first result was saved, use q1292/305 roots at k_ref to seed the next reduced periods, with the same physical and closure/winding acceptance. At k0=1.1813714997082354 the following roots were directly polished (binary128):
|q|kind|root|R|
|--:|--:|--:|--:|
|5473|2|-.3587406688834186618494308548827757|.16190190596605854|
|5473|2|.5137357189727671519472092213186998|-.16337849610399963|
|23184|2|-.3587406700442591005514140617969294|.11650212414935935|
|23184|1|.6687587900416813729139801487696088|-.11729825111648614|

The positive residues decrease at this k, so refine crossings at higher k. Brent on [k0,k0+.000005], exact binary128 orbit evaluations at each double parameter, initial roots predicted linearly from k0. Positive roots shift by about -1.1098 dk. q1292→5473 gives 1.1813749984081585, crossing residue .18002742985, mismatch -3.294e-13. q5473→23184 first failed damping because half-shot tolerance 2e-29 was too restrictive; relax it to 2e-26 in high.cpp, retaining closure acceptance <1e-23, min separation, winding and all physical inequalities. Final crossing at k_high=1.1813748223512412, positive residues mismatch -9.88723e-13. The two finite crossings differ by 1.760569173e-7, not a rigorous critical-parameter uncertainty. At k_high alpha=67.0694732507914 degrees, beta=180-alpha, opening45.86105349841719 degrees.

At k_high the six independently polished orbits are:
|q|kind|root|R|W|
|--:|--:|--:|--:|--:|
|1292|2|-.3587443950650444639223371379797781|.17980222424938919442|-7.924050000761450951269616592479915|
|1292|1|.668769847782515330511259540343722|-.18161546892221599538|-7.924050000658841692471433768546854|
|5473|2|-.3587443563055058497842270668719323|.17906867226310921164|-33.56633372226465360857757167216796|
|5473|2|.5137418825166759016508151376207502|-.18085178744523731325|-33.56633372226354405569451397117138|
|23184|2|-.3587443574602988127180119599179815|.17906867226212048887|-142.1893848896806424691842125924334|
|23184|1|.6687681355155319721213561024494427|-.18085528084478413524|-142.1893848896806304270008334701599|

Max closure 1.181e-26, min separation9.10449e-6, max binary128 winding error<6e-27. Independent float64 ballistic audit 59898 reduced collision states, all physically admissible, maximum difference including normal collision position and reconstructed outgoing canonical coordinates 2.220446049250313e-15, minimum height .12200402065596494, minimum flight margin .0783436926603487, min -vx .10368758915566878. Winding errors <1e-9 in float64. This audit uses independent ballistic propagation/reflection at each iterated functional-map state, not an independent long orbit integrator.

|q|action gap|central difference R_k (k_high +/-1e-9)|
|--:|--:|--:|
|1292|1.02609258798182823933061e-10|1278.3645323813380827982327141|
|5473|1.10955288305770099658e-12|5431.2049113324015399783655870|
|23184|1.20421833791222735e-14|23166.68374363491261258133220725|

Adjacent gap ratios 92.47802458537413 and 92.13884626448644; adjacent positive residue derivative ratios 4.24855725715039 and 4.26547775711736. Last ratios differ from 108 standard-map finite-period estimates by +.00067761% and -.00193955% respectively. Earlier lower-period estimates improved; all models' values are numerical finite-period estimates and should not be treated as known exact limits. In particular equality of action scaling and normalized canonical area scaling not yet checked here. This is strong independent evidence for the fourth-metallic scaling in the physical symmetric gravitational wedge, not merely the formal quadratic map. No full normalized return surfaces or autonomous wedge-seeded cycle yet; next construct them in a canonical angular chart with reversor and hull phase matching, as in 132–134. No satellite or asymmetric search performed, as the central alternating branch sufficed.

Reproduce: at k0 use precise.cpp with p=1292,q=5473,kind=2, seeds -.3587407076887868873 and .5137320835013243365, k0=k1=k0, step1e-8; save f5473p.log,f5473n.log. For p=5473,q=23184 use kind2 seed -.35874066888341866184943 and kind1 seed .668760514965931038381086; save f23184p.log,f23184n.log. Existing f1292*.log above. Build high.cpp with g++ -O2 high.cpp -lquadmath -o high. OPENBLAS_NUM_THREADS=1 python crossing.py (q5473→23184); for the previous crossing set the loop to [(1292,5473)] and executable to ./precise. Run python audit_high.py on the resulting h*.log. Exact executed blobs high.cpp d222dec41b136b6b24fa80c7a5e239f28af6377e, crossing.py 9a5fdd3911684d381080110c74f0c145bf16a08e, audit_high.py fbcb05ebda71849825078dd63579543fcd84c05d verified. No interval certification, manuscript edits, literature priority claim or inference of Planck's constant.
