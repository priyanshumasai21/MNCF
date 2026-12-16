# Workbench report

Created 2026-12-16T21:39:54.621Z. Grid 256 × 256 px over 60 µm (0.2344 µm/px). Composition from BSD A+B+C+D.

## Registration

| Channel | Reference | Offset (µm) | Confidence | r | Note |
|---|---|---|---|---|---|
| SE.tif | BSD slope |∇h| | -0.0073, 0.0073 | 1 | 0.473 |  |
| BSD_A.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_B.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_C.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_D.tif | — | 0, 0 | — | — | same scan as the reference |
| EDS_Cu.tif | BSD sum | 0.404, -0.3037 | 0.966 | 0.585 | contrast inverted vs reference |
| AFM.tif | BSD-derived height | 1.4006, 0.9096 | 0.834 | 0.931 |  |

## BSD height vs AFM

r = 0.9336, RMSE 0.505 on 10.066 relief. Agree 91%, Z-biased 1%, AFM needed 8%.

## Next measurements

λ = 0.012 per minute, budget 60 min.

| Rank | Region | Uncertainty | Next | Why |
|---|---|---|---|---|
| 1 | R9 | 0.3369 | AFM frame | 34% uncertainty, mostly composition. AFM frame buys 0.35 gain for 16.7 min; next best is Point EDS spectrum (0.11 vs 0.15). |
| 2 | R13 | 0.3284 | AFM frame | 33% uncertainty, mostly composition. AFM frame buys 0.34 gain for 16.7 min; next best is Point EDS spectrum (0.11 vs 0.14). |
| 3 | R3 | 0.3278 | AFM frame | 33% uncertainty, mostly composition. AFM frame buys 0.34 gain for 16.7 min; next best is Point EDS spectrum (0.11 vs 0.14). |
| 4 | R2 | 0.3257 | AFM frame | 33% uncertainty, mostly composition. AFM frame buys 0.33 gain for 16.7 min; next best is Point EDS spectrum (0.11 vs 0.13). |
| 5 | R12 | 0.3237 | AFM frame | 32% uncertainty, mostly composition. AFM frame buys 0.32 gain for 16.7 min; next best is Point EDS spectrum (0.11 vs 0.12). |
| 6 | R5 | 0.3208 | AFM frame | 32% uncertainty, mostly composition. AFM frame buys 0.36 gain for 16.7 min; next best is Point EDS spectrum (0.13 vs 0.16). |
| 7 | R6 | 0.3165 | Point EDS spectrum | 32% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is AFM frame (0.11 vs 0.11). |
| 8 | R11 | 0.3156 | Point EDS spectrum | 32% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is AFM frame (0.11 vs 0.11). |
| 9 | R4 | 0.3156 | Point EDS spectrum | 32% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is AFM frame (0.10 vs 0.11). |
| 10 | R1 | 0.3084 | Point EDS spectrum | 31% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is AFM frame (0.11 vs 0.12). |
| 11 | R10 | 0.302 | Point EDS spectrum | 30% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is AFM frame (0.08 vs 0.11). |
| 12 | R8 | 0.2941 | Point EDS spectrum | 29% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is AFM frame (0.08 vs 0.11). |
| 13 | R15 | 0.2818 | Point EDS spectrum | 28% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is AFM frame (0.05 vs 0.13). |
| 14 | R14 | 0.2348 | Point EDS spectrum | 23% uncertainty, mostly topography. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is AFM frame (0.11 vs 0.13). |
| 15 | R7 | 0.2124 | Point EDS spectrum | 21% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is AFM frame (0.05 vs 0.13). |
| 16 | R16 | 0.1931 | Point EDS spectrum | 19% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.12). |

## Accuracy against the correct answer

5 of 5 checks correct; accuracy score 0.978 (1 = exact). Source: truth.json.

| Check | Found | Correct | Error | Factor | Score | Result |
|---|---|---|---|---|---|---|
| AFM offset | 1.4006, 0.9096 | 1.4, 0.9 | 0.0096 µm | 1.0034 | 0.9795 | correct |
| EDS offset | 0.404, -0.3037 | 0.4, -0.3 | 0.0054 µm | 1.0108 | 0.9884 | correct |
| BSD height vs true height | 0.9613 | — | 0.3723 nm | — | 0.9613 | correct |
| AFM after registration vs true height | 0.9686 | — | 0.3394 nm | — | 0.9686 | correct |
| Heavy phase from BSD vs true phase | 0.9924 | — | —  | — | 0.9924 | correct |
