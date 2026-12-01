# Shared figures

New illustrations for both language versions belong here. Historical figures remain in the repository-level figures directory and archive. Figure 1: `wedge-geometry.tex`, a language-independent TikZ diagram with calculated ballistic segments. The initial point is (1.05,1.05 tan 20°), outgoing velocity angle 124.5°, normalized energy 1 and wall angles 20°/70°. Collision times, reflection, energy, and focus/directrix distances were numerically checked; TeX compilation is pending. Five historical EPS figures and the 2021 PDF are still pending upload.

Figure 4: `wedge-branches.tex`. Exact branch domains for 30°/140° from the intersection of the unit disk and its inverse shear; TikZ samples the analytic ellipse (181 points). Independent ballistic-time classification: 44402 interior states, 0 disagreements; counts (same, cross) by wall: 8770, 13431, 5911, 16290. Compilation and visual acceptance pending.

Figure 5: `central-orbit.tex`. Retracing orbit for 65°/130°, energy 1; collision points, focus, and degree-elevated ballistic quadratic are computed from section 6. Maximum coordinate discrepancy of rounded Bezier controls at 1001 samples: 4.726341540362e-11. Compilation/visual acceptance pending. Reproduce with `research/scripts/verify_central_orbit.mjs`.
