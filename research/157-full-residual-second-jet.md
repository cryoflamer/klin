# 157. Full weighted residual and guard directional second jet

2026-12-04. VERIFIED on synthetic three-phase degree6 example; OPEN on actual bronze coefficients. Continues 156. No manuscript edits. Exact residual layout of 151/weighted.py: [f,h,d,100*g,300*gd]; guard [cg,cd]. New scripts/157/residual_jet.py chains the 156 Step jet on S0,S1,S2,A,B,M and the 154 commutator jet on independent and direct phase pairs, including incoming acceleration. Both orders satisfy sum(h)=d. Fixed reflection, signs, weights and grid ordering retained. Return first and second derivatives (not Taylor coefficients) for objective and guards. No new stationary or phase root solves. This is the derivative assembly, not yet an accepted optimization step.

Synthetic test degree6 R1.05 m3 sign+1, reversible polynomial pair c11=-R², c20=c02=.501 R²/2, B linear ±.2R, c40=c04=.0001. Seed independent phases from two successive renormalizations, perturb them with seed157, scales 1e-6 base, 1e-5 tangent, 2e-6 acceleration. Common fixed feasible train grids 13/20/19, guard20/28/30 for both independent and direct; no claim of global coverage. First derivative relative error vs legacy matvec/tangent residual 2.6278539595390016e-13, guard 2.8980515475525024e-13.

Columns: h, relative central FD first residual, second residual FD, second guard FD, central FD of first residual jet, central FD of first guard jet.
```
0.1 7.745760792307116e-06 5.174016168918093e-06 5.181258519053008e-06 7.679288095854744e-06 7.678562625596226e-06
0.05 1.9372733197359276e-06 2.695382767127719e-06 2.680642152828016e-06 1.919823979627199e-06 1.919602790903053e-06
0.025 5.002818946835143e-07 8.876608301766518e-06 9.485742826609097e-06 4.795736474555853e-07 4.794268459748448e-07
0.0125 7.189616804696877e-08 0.00014806755642032463 0.000148939569099391 1.21725259681789e-07 1.2178779749444038e-07
PASS
```
Signed curved input V±h*u+h²*v/2, legacy tangent direction u±h*v. All assertions passed. The last two columns exhibit second-order convergence, while second residual differences worsen at small h. This verifies complete derivative assembly on this test, not bronze convergence or full optimization acceptance.

Reproduce: OPENBLAS_NUM_THREADS=1 PYTHONPATH=research/scripts/138:research/scripts/139:research/scripts/154:research/scripts/156 python research/scripts/157/test_residual_jet.py. Executed Python3.13 NumPy2.3.5 SciPy1.17.0 using retained local relevant definitions from 138 and copied relevant phase.py functions from 139 (unrelated imports omitted). Lightweight deterministic synthetic test; no expensive intermediate or accepted actual numerical state generated. Actual 152 arrays still unavailable. Next wire into constrained quadratic solve, preserve all acceptance criteria, and recover or reconstruct real bronze seed with durable checkpoints.
