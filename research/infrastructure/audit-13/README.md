# Аудит наукового архіву — #13

Зріз: 9a5cc8e91974a3fe01b211b85c8fa4e073522a0a. Повне Git tree, truncated=false. 764 blobs under research/: 264 numbered notes, 7 unnumbered root files, 450 scripts/support files, 42 checkpoint files, 1 result. All paths, Git blob identities, sizes and primary categories are recorded in [inventory.json](inventory.json). No file was moved or changed. Counts refer to the frozen snapshot, not directories. 

## Запропонована класифікація

| Код | Записи | Файли | Призначення |
|---|---:|---:|---|
| GEO | 30 | 76 | Геометрична реалізація |
| HB | 7 | 7 | Загальна теорія HB/UHB |
| SEP | 14 | 59 | Резонанси та сепаратриси |
| CODE | 14 | 31 | Функціональні коди, ізохронність |
| INT | 4 | 5 | Інтегровність |
| PUB | 4 | 13 | Публікації, огляди й редакційні матеріали |
| ACT | 24 | 66 | Дія і фізичний масштаб |
| MET | 79 | 295 | Металева ренормалізація |
| QNT | 35 | 88 | Квантові карти і спектри |
| MAG | 53 | 120 | Магнітна CHM |
| COMMON | 0 | 4 | Спільна підтримка |

Primary category is a navigation decision, not a scientific conclusion. Review based on full filenames, prior synthesis 203 and selected primary notes (63,107,260,264,257,263), plus existing README and scripts README; not a line-by-line reading or mathematical revalidation of all 264 notes. Secondary tags are selected known links, not exhaustive. Numbered supporting files are provisionally associated by numeric prefix, unnumbered scripts by filename; #17 must refine ambiguous relationships. Track dependencies are thematic, not a complete proof-dependency DAG.

## Exceptions and dependencies

- 76 has two distinct notes: keep both exact paths, do not collapse by integer. 163 lacks a standalone note but has a script and manifest, which references external Library arrays and dependencies 138,139,154,156,157,158. External arrays not restored in this audit. The manifest claims prior verification; this audit does not independently confirm it.
- 141 has a nonstandard filename with spaces and Ukrainian text; preserve exact path. Unnumbered script association is provisional. Historical README stops at 239 in its latest appended segment; use inventory not README as complete enumeration.
- MAG and CODE are active now; others remain thematic categories, not automatically active workstreams. PUB is editorial workflow; COMMON shared support. Do not create empty directory trees for every historical theme until needed. Shared mathematical links include HB→CODE/GEO/QNT, MAG→CODE/GEO/SEP, MET→CODE/SEP, ACT→MET/QNT. Direction denotes uses/related-to, not mandatory issue blocking.
- Active state: MAG #8/#10, accepted numerical checkpoint 263; CODE #11 is deferred for exact nonlinear isochrony, latest research 264 at snapshot. Do not change issue status by inference from numerical activity. Infrastructure #12–19 is separate. Existing #1–7 and #9 retained.

## Proposed transition

Keep all existing paths unchanged. Introduce research/tracks/<slug>/ for new active tracks only, each README and STATE and notes/scripts/checkpoints/results as needed. Use MAG-001 and CODE-001 independently; historical paths plus SHA remain stable identifiers. New STATE references exact accepted checkpoint and next issue, not latest global HEAD. Avoid simultaneous edits to global indexes; generate indexes from per-track metadata. Confirm standard in #14 before implementation #15. Historical detailed association and links in #17; validator in #18; actual restoration #19. No claims of scientific verification or external data availability from inventory alone.

## Verification

Enumerated immutable tree with 764 unique blob paths, every path classified (including provisional/common), no dropped notes. Missing numeric note 163, duplicate 76. Snapshot coverage verified programmatically. Current HEAD must be re-read before committing; a delta after snapshot is a separate audit, not a reason to overwrite concurrent research.
