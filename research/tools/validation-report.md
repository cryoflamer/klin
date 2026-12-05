# #18 — первинна перевірка архіву та відновлення Research 259

2026-12-05. [Перший CI запуск](https://github.com/cryoflamer/klin/actions/runs/47507346531) на 7f6e9e161b11f90849d3bf4a3396b0d57ab428e2: 10/10 unit tests passed; archive validation found exactly one error, SHA-256 mismatch in research/checkpoints/259/sector-overlap.json. 35 manifests, 53 verified local files, 25 external file declarations, 764 historical paths, two tracks. Three warnings about nested extension metadata. External files not independently retrieved.

The original manifest 259 declares 2218 bytes, SHA-256 2b0fbe214427efef44825791d8077671e2f20f0b3a16620cd6b4aa2777108fab. Before repair the actual 2218-byte file SHA-256 was 889e3183dc69bed0842490b5cfa3373acc4f017010bb0cf3b70bcbc5ef0d124e, Git blob 96ee247ca1954fda595873075b3fb178bac578b6. Copied the file exactly (local Git blob matched), tested all single decimal-digit substitutions against the unchanged original hash, found a match at zero-based byte offset 1335 (3 -> 5). In the N=1024 row, second x_end component, the only difference:
- before: 0.147460047542803820368483741526314322500535160039
- restored: 0.147460047542803820368483741526514322500535160039

The corrected 2218 bytes match the original manifest SHA-256 exactly; local Git blob cf338d2093d103b72d4df4ab42d5fa86a7ff7d2f. This is recovery against the pre-existing cryptographic commitment, not a newly fitted or rounded sample. Original bytes remain accessible in Git history; manifest not modified, no scientific claims changed, no new numerical integration. Historical #13 inventory and #17 index are frozen to their stated snapshot, not rewritten; this repair is explicitly documented as a later delta. The first CI error is not suppressed or allowlisted. Re-run validator on the repaired archive.

Scope: no external Library file restoration and no additional physics computation. #19 separately tests actual numerical state loading and parallel commits.
