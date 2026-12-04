# 165. Matched linear versus analytic quadratic physical correction

2026-12-04. NUMERICAL. Actual 163/164 arrays recovered locally, SHA-256 verified. Same base, direction, fac=.125, all original grids and nonlinear model of 164. Only difference: omit fac² acc. Both pass unchanged 158 acceptance. NumPy2.3.5 SciPy1.17.0 Numba0.65.1 Python3.13.5. Exact executed compare.py saved. Local reduced 138/139 definitions as in 164. No standard-map coefficients.

|metric|linear|quadratic|
|--|--:|--:|
|weighted norm|0.26514286886038513|0.26493399240946475|
|direct train L2|0.000828147167324054|0.0008273613110528724|
|block L2|0.024038020974901507|0.02403796292717555|
|transport L2|0.02403849225176095|0.02403840959951692|
|direct closure L2|0.02421087849245447|0.02421361283764679|
|independent guard max|0.00017020766782938068|0.00017017883752901142|
|direct guard max|0.0001706032036681293|0.0001704986026536126|
|independent validation max|0.00016781389893216758|0.00016778729452704422|
|direct validation max|0.0001682016251958185|0.00016809767350178806|
|independent train L2|0.0008267044780811521|0.0008270819776275483|

Quadratic weighted merit improves by 0.078779% relative to matched linear, eight of ten metrics improve; direct closure and independent train slightly worsen relative to linear (still improve over base). Thus benefit small at this damped step. Not evidence of asymptotic superiority; no convergence proof. Preserve linear alternate as diagnostic, continue from 164 quadratic accepted state. Exact linear candidate stored and rematerialized, byte identical, finite NPZ; manifest specifies restoration. No manuscript edits.
