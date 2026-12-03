# 151. Bronze lens refinement at degree 56

2026-12-03. NUMERICAL. Continuation of 150. No manuscript edits. Actual /tmp/klin150/step2/transport.npz retained. Zero-pad ALL three independently optimized coefficient pairs from n48 to n56, R1.05 unchanged, sign unchanged, using numpy:
```python
p=np.load('/tmp/klin150/step2/transport.npz')
c=np.zeros((3,2,57,57))
c[:,:,:49,:49]=p['c'].reshape(3,2,49,49)
np.savez('seed56.npz',c=c.reshape(3,-1),sign=p['sign'],R=p['R'])
```
No standard-map coefficients used. Use unchanged scripts/150/cache.py with weight100, Krylov80,ridge .03, in /tmp/klin151. Train43/99/93, guard69/127/112, validation58/115/96. Three bounded executions with cache reuse were interrupted after basis, positive curvature sample, and second correction cache respectively; full nonlinear trial completed separately with 148/trial.py. Both QPs succeeded, maximum normalized guard constraints .4182354742297287 and .42158040995810764. Predicted direct residual2.0202387428600947e-5, block2.3236247730350738e-5, direct train2.2630112630586563e-7 (already higher than base). Curvature norm3.27047448695452e-5, directional FD discrepancy .006009344358077943, first correction norm .0008353251871863472, second8.17111214311152e-6, remaining half-curvature8.693691377271136e-6.

|quantity|padded base|full trial|
|--|--:|--:|
|block residual|4.464290986456653e-5|2.3395370540988977e-5|
|direct residual|4.4054178960380175e-5|2.0944269621439214e-5|
|independent train L2|3.612435955585765e-7|2.1377197553720183e-7|
|direct train L2|2.0761269185914566e-7|2.2570567816035005e-7|
|both guard maxima|3.768915530777406e-7|1.3505952950465527e-7|
|both validation maxima|3.6212283893721775e-7|1.2634656421095514e-7|

Transport norms [1.96044238e-5,5.25116121e-6,3.56656615e-6]. All fixed points evaluated without domain errors. Trial REJECTED solely because direct training L2 increased; no accepted transport.npz. Do not weaken old acceptance rule. Note direct train drops significantly just by recollocation on padded base, making this constraint more demanding. Need direct training penalty or constraint stronger in direction computation.

Reproduce from /tmp/klin151: OPENBLAS_NUM_THREADS=1 PYTHONPATH=/tmp/klin139:/tmp/klin138 python /tmp/klin150/cache.py seed56.npz 100 80 .03 > run.log (repeat exact command to resume); then python /tmp/klin148/trial.py seed56.npz 100 80 .03 correction.npz 1 > trial.log. Same environment. Existing scripts hashes09552b59f2b79db178bddfc85efd236f668d1ae7 and dd3555d2bfb2e95058fae3497b92c4653fd207a8. No new accepted cycle or function comparison yet.


## Accepted reweighted degree56 step

Same padded base, same projected unweighted matrices from basis.npz, same independent training weight100, but direct training weight300 in objective and curvature compensation; Krylov80, ridge .03, guard caps unchanged. This reuses only the unweighted projected derivative matrices and orthonormal basis; new curvature samples calculated in separate directory. Both QPs succeeded, normalized caps .4651633334972228,.45116630655786305. Linear prediction block2.877062249738213e-5,direct2.6456841278870645e-5, independent train2.228717132845331e-7,direct train1.6362865003750568e-7. Weighted curvature norm .00010875702489428919, relative FD discrepancy .009376480462984503, correction norm .0007224962318221367, second3.5566822742329375e-5, remaining half-curvature3.14062159239317e-5. Two bounded executions interrupted after positive curvature and correction cache respectively; separate nonlinear full trial completed.

|quantity|padded base|accepted full step|
|--|--:|--:|
|block residual|4.464290986456653e-5|2.9780805540226302e-5|
|direct residual|4.4054178960380175e-5|2.7682492257436904e-5|
|independent train L2|3.612435955585765e-7|2.2576793478851733e-7|
|direct train L2|2.0761269185914566e-7|1.7062968150863918e-7|
|both guard maxima|3.768915530777406e-7|1.4460628305901224e-7|
|both validation maxima|3.6212283893721775e-7|1.3436007473277556e-7|

Transport norms [2.68089014e-5,4.16820220e-6,3.97106925e-6]. All 308 guard and 269 validation points feasible, full step accepted. Acceptance merit uses same reweighted objective, every individual acceptance inequality retained. This is the first accepted optimization at n56; no standard-map coefficient used. Actual /tmp/klin151/weighted/transport.npz. Reproduce in weighted subdirectory, copy ../basis.npz, OPENBLAS_NUM_THREADS=1 PYTHONPATH=/tmp/klin139:/tmp/klin138 python ../weighted.py ../seed56.npz 100 80 .03 > run.log (repeat to resume), then python ../trial_weighted.py ../seed56.npz 100 80 .03 correction.npz 1 > trial.log. Exact executed scripts blobs53b29606172f448a27dc2ee0695a47c8c3dc75c3 and dd38f8c0b85062766e659aca59592f027c3b0bea verified. No uniform domain or convergence proof.


## Degree64 audit and repeated function-level comparison

From accepted weighted/transport.npz, use phase zero, no reoptimization. 148/resolution.py at n64: direct residual2.7731305906782306e-5 (increase .1763% relative to optimized n56), Lambda40.172727620976715, residues [-.20516456258121754,-.20523395570959774,.2021686136942471]. Independent phase grid N15 span .79 offset .47, counts88/167/152, phase maxima8.2059650796662e-8,2.7668047852813515e-8,9.999905348223592e-9. All 407 selected points feasible by construction. This is a sampled audit, not a uniform bound, and degree64 is not optimized.

Repeat unchanged 150/compare.py on 19x19 [-.9,.9]^2, lens n56, standard n64 from 140; same cyclic alignment and reflection signs as 150, no fit. Lambda lens40.17272713655847, standard40.17453159641947, relative discrepancy .0044915%. Lens residues [-.20516456258121754,-.20523395476149353,.20216862588132312]; standard [-.20524535067320107,.20223001947892538,-.20524668859693365].

|lens phase|standard phase|sign|action|relative action error 150|relative action error 151|mixed derivative error 150|mixed derivative error 151|
|--:|--:|--:|--|--:|--:|--:|--:|
|0|2|-1|G|.00017672515582960134|.00012675868873451634|.00079428|.00053992|
|0|2|-1|H|.00021983065682228264|.0001575576870239341|.0039011|.00268602|
|1|0|+1|G|.0000698964460381637|.0000548003814842908|.00178744|.00136729|
|1|0|+1|H|.00007012172568274452|.00005994484855792107|.00048375|.00037225|
|2|1|+1|G|.00011623601542163077|.00008401622696773504|.00019781|.00014315|
|2|1|+1|H|.00015284198872871375|.00011093284671446784|.00027907|.00020394|

Absolute action errors .00026564,.00253736,.00012291,.00061989,.00011749,.00063857; max first derivative errors .0003754,.00215125,.00024718,.00057464,.00013925,.00056898; max pure second derivative errors .00076871,.00226596,.00141553,.00055515,.000239,.00031887 (printed precision). All six relative action and mixed derivative discrepancies decrease compared to 150 at same comparison degrees and grid. All 18 tabulated action/first/pure second derivative maxima decrease too. This is a trend over one accepted refinement, not a proof of convergence or exact agreement; H includes large linear terms, mixed derivatives still differ at up to .002686. No standard-map coefficients entered optimization; comparison only after acceptance.

Reproduce from /tmp/klin151/weighted: OPENBLAS_NUM_THREADS=1 PYTHONPATH=/tmp/klin139:/tmp/klin138 python /tmp/klin148/resolution.py transport.npz 64 > audit64.log; same environment python /tmp/klin150/compare.py transport.npz /tmp/klin140/bronze/phase3_64_100.0.npz > compare.log. Both exited0. No new spectrum, silver refinement or manuscript change. Next continue n56 with explicit direct training weight and unchanged acceptance; optimize at n64 when resolution effect is substantial. Target residual 1e-7 not yet achieved.
