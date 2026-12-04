# 164. First accepted analytic-curvature correction of the physical bronze lens

2026-12-04. NUMERICAL. Continues 163. Restored base and proposal from Library; SHA256 matched, all arrays finite; Q@a and Q@ac reproduce corrections exactly. Recomputed all 10 nonlinear baseline metrics, exactly equal to saved values. Local relevant definitions from 138/139 (omitted unrelated routines and derivative-only Step caches); trial164.py reproduces model, metrics and acceptance of 158. No standard-map coefficients used. Previous full and half failures are historical reports; this turn .25 rejected range/twist, .125 accepted. Fixed train, guard and validation grids from 163, no resampling or relaxed thresholds. Candidate W=V+.125 dv+.125² acc.

|metric|base|accepted|
|--|--:|--:|
|weighted norm|0.30254935831458035|0.26493399240946475|
|direct train L2|0.0009451113146224683|0.0008273613110528724|
|block L2|0.027157408527713197|0.02403796292717555|
|transport L2|0.027157408527713197|0.02403840959951692|
|direct closure L2|0.027157408527713197|0.02421361283764679|
|independent guard max|0.00019455905946386132|0.00017017883752901142|
|direct guard max|0.00019455905946386132|0.0001704986026536126|
|independent validation max|0.00019181924491129543|0.00016778729452704422|
|direct validation max|0.00019181924491129543|0.00016809767350178806|
|independent train L2|0.0009451113146224683|0.0008270819776275483|

All acceptance inequalities passed. Weighted norm down 12.43%, direct closure down 10.84%, both guard and both validation maxima decrease. This is a new accepted step from the restored early n48 baseline, not yet an improvement on the historical n56 result of 152. No isolation of benefit of quadratic vs linear correction; requires matched nonlinear comparison. No continuum or universal billiard proof. Actual three-phase accepted float64 NPZ saved to Library, rematerialized, byte compared and loaded; exact immutable ID, SHA256 and restoration procedure in checkpoints/164/manifest.json. Next relinearize with fixed grids and preserve proposal, compare linear-only step if useful. No manuscript edits.
