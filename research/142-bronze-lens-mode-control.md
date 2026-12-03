# 142. Spectral control of the bronze lens cycle

2026-12-03. Continuation of 141. NUMERICAL. No manuscript edits.

## Spectrum at the last independent lens checkpoint

Use actual /tmp/klin141/refine/phase3_48_1000.0.npz, n48, R=1.05, m3. Unchanged scripts/140/spectral.py; no optimization, no standard-map coefficients. Cycle coefficient residual .027157408527713197, Lambda40.20089752169243. Independent phase grid N13 span .78 offset .23, counts69/127/112, max defects 1.8133257636887556e-5,7.772565404406961e-5,.00019455905946386132. 19x19 action discrepancies G .01136192,H .05125526; mixed .0171792,.04354501.

|ambient eigenvalue|phase1 commutator tangent RMS|phase2|phase3|
|--|--:|--:|--:|
|1971.3473644912617|.9086062731511187|14.126141519953023|157.73241432170104|
|35.756255907765016|.0006490746170962324|.002658470164078059|.006467694930371335|
|.18673982903432476 ± .3824987720309888i|.1726628885333305|.1755747195677723|.06064763087819273|
|-.2283721847807608|.4984747357398886|.5819236838952747|.13487322681898312|

Max algebraic residual3.88e-10. Compare standard-map 140 1961.40026759 and37.40215646. The largest direction violates sampled commutation much more than second; this is NOT a proof of the physical restricted spectrum or that accumulated error is solely in this direction. Away from exact fixed point eigenvalues describe local derivative of the reflected three-step algorithm. Reproduce: from /tmp/klin142 OPENBLAS_NUM_THREADS=1 PYTHONPATH=/tmp/klin139:/tmp/klin138 python /tmp/klin140/spectral.py 3 48 /tmp/klin141/refine/phase3_48_1000.0.npz > spectrum.log. Existing script 140 exact blob762d4a3309a0c42e6e7026c29334e2f0fe53e2cb. Next explicitly test low-rank correction and quantify remaining errors.
