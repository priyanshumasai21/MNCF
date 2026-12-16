# Workbench report

Created 2026-12-16T12:45:51.121Z. Grid 256 × 256 px over 60 µm (0.2344 µm/px). Composition from BSD A+B+C+D.

## Registration

| Channel | Reference | Offset (µm) | Confidence | r | Note |
|---|---|---|---|---|---|
| SE.tif | BSD slope |∇h| | -0.0073, 0.0073 | 1 | 0.473 |  |
| BSD_A.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_B.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_C.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_D.tif | — | 0, 0 | — | — | same scan as the reference |
| EDS_Cu.tif | BSD sum | 0.4283, -0.3 | 0.966 | 0.557 | contrast inverted vs reference |
| AFM.tif | BSD-derived height | 1.3981, 0.9024 | 0.944 | 0.884 |  |

## BSD height vs AFM

r = 0.886, RMSE 0.6517 on 10.028 relief. Agree 91%, Z-biased 1%, AFM needed 8%.

## Next measurements

λ = 0.012 per minute, budget 60 min.

| Rank | Region | Uncertainty | Next | Why |
|---|---|---|---|---|
| 1 | R11 | 0.3269 | AFM frame | 33% uncertainty, mostly composition. AFM frame buys 0.33 gain for 16.7 min; next best is Point EDS spectrum (0.11 vs 0.13). |
| 2 | R2 | 0.3248 | AFM frame | 32% uncertainty, mostly composition. AFM frame buys 0.33 gain for 16.7 min; next best is Point EDS spectrum (0.11 vs 0.13). |
| 3 | R9 | 0.3208 | AFM frame | 32% uncertainty, mostly composition. AFM frame buys 0.31 gain for 16.7 min; next best is Point EDS spectrum (0.11 vs 0.11). |
| 4 | R3 | 0.3185 | AFM frame | 32% uncertainty, mostly composition. AFM frame buys 0.31 gain for 16.7 min; next best is Point EDS spectrum (0.11 vs 0.11). |
| 5 | R13 | 0.3134 | Point EDS spectrum | 31% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is AFM frame (0.10 vs 0.11). |
| 6 | R12 | 0.3118 | Point EDS spectrum | 31% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is AFM frame (0.09 vs 0.11). |
| 7 | R10 | 0.3083 | Point EDS spectrum | 31% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is AFM frame (0.09 vs 0.11). |
| 8 | R5 | 0.3083 | AFM frame | 31% uncertainty, mostly composition. AFM frame buys 0.33 gain for 16.7 min; next best is Point EDS spectrum (0.13 vs 0.13). |
| 9 | R1 | 0.303 | Point EDS spectrum | 30% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is AFM frame (0.10 vs 0.12). |
| 10 | R4 | 0.3012 | Point EDS spectrum | 30% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is AFM frame (0.07 vs 0.11). |
| 11 | R15 | 0.3005 | Point EDS spectrum | 30% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is AFM frame (0.09 vs 0.13). |
| 12 | R6 | 0.2971 | Point EDS spectrum | 30% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is AFM frame (0.07 vs 0.11). |
| 13 | R8 | 0.2822 | Point EDS spectrum | 28% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is Zoomed BSD (0.05 vs 0.11). |
| 14 | R14 | 0.2398 | Point EDS spectrum | 24% uncertainty, mostly topography. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is AFM frame (0.12 vs 0.13). |
| 15 | R16 | 0.2059 | Point EDS spectrum | 21% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.12). |
| 16 | R7 | 0.1984 | Point EDS spectrum | 20% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is Zoomed BSD (0.04 vs 0.13). |

## Accuracy against the correct answer

5 of 5 checks correct; accuracy score 0.9478 (1 = exact). Source: truth.json.

| Check | Found | Correct | Error | Factor | Score | Result |
|---|---|---|---|---|---|---|
| AFM offset | 1.3981, 0.9024 | 1.4, 0.9 | 0.003 µm | 0.9998 | 0.9935 | correct |
| EDS offset | 0.4283, -0.3 | 0.4, -0.3 | 0.0283 µm | 1.0459 | 0.9396 | correct |
| BSD height vs true height | 0.9099 | — | 0.5605 nm | — | 0.9099 | correct |
| AFM after registration vs true height | 0.9708 | — | 0.327 nm | — | 0.9708 | correct |
| Heavy phase from BSD vs true phase | 0.9252 | — | —  | — | 0.9252 | correct |
