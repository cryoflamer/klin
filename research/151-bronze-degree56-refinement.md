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
