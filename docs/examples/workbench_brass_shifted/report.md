# Workbench report

Created 2026-12-16T21:39:08.552Z. Grid 256 × 256 px over 60 µm (0.2344 µm/px). Composition from BSD A+B+C+D.

## Registration

| Channel | Reference | Offset (µm) | Confidence | r | Note |
|---|---|---|---|---|---|
| SE.tif | BSD slope |∇h| | -0.0052, -0.0121 | 1 | 0.944 |  |
| BSD_A.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_B.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_C.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_D.tif | — | 0, 0 | — | — | same scan as the reference |
| EDS_Cu.tif | BSD sum | -0.7401, 0.5458 | 1 | 0.852 | contrast inverted vs reference |
| AFM.tif | BSD-derived height | 2.1855, -1.3108 | 1 | 0.987 |  |

## BSD height vs AFM

r = 0.9938, RMSE 0.8695 on 44.131 relief. Agree 90%, Z-biased 1%, AFM needed 8%.

## Next measurements

λ = 0.012 per minute, budget 60 min.

| Rank | Region | Uncertainty | Next | Why |
|---|---|---|---|---|
| 1 | R13 | 0.3495 | AFM frame | 35% uncertainty, mostly BSD-vs-height ambiguity. AFM frame buys 0.36 gain for 16.7 min; next best is Point EDS spectrum (0.10 vs 0.16). |
| 2 | R5 | 0.3102 | AFM frame | 31% uncertainty, mostly composition. AFM frame buys 0.34 gain for 16.7 min; next best is Point EDS spectrum (0.12 vs 0.14). |
| 3 | R11 | 0.3074 | Point EDS spectrum | 31% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is AFM frame (0.10 vs 0.11). |
| 4 | R9 | 0.2954 | Point EDS spectrum | 30% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is AFM frame (0.09 vs 0.11). |
| 5 | R15 | 0.2814 | Point EDS spectrum | 28% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is AFM frame (0.05 vs 0.11). |
| 6 | R14 | 0.2666 | Point EDS spectrum | 27% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is AFM frame (0.11 vs 0.13). |
| 7 | R12 | 0.2482 | Point EDS spectrum | 25% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.11). |
| 8 | R6 | 0.2452 | Point EDS spectrum | 25% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.11). |
| 9 | R7 | 0.2447 | Point EDS spectrum | 24% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.11). |
| 10 | R3 | 0.2372 | Point EDS spectrum | 24% uncertainty, mostly composition. Point EDS spectrum buys 0.14 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.13). |
| 11 | R8 | 0.2055 | Point EDS spectrum | 21% uncertainty, mostly composition. Point EDS spectrum buys 0.14 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.13). |
| 12 | R10 | 0.2029 | Point EDS spectrum | 20% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is Zoomed BSD (0.04 vs 0.12). |
| 13 | R16 | 0.1973 | Point EDS spectrum | 20% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.12). |
| 14 | R1 | 0.1884 | AFM frame | 19% uncertainty, mostly BSD-vs-height ambiguity. AFM frame buys 0.38 gain for 16.7 min; next best is Zoomed BSD (0.04 vs 0.18). |
| 15 | R4 | 0.1849 | AFM frame | 18% uncertainty, mostly BSD-vs-height ambiguity. AFM frame buys 0.35 gain for 16.7 min; next best is Point EDS spectrum (0.02 vs 0.15). |
| 16 | R2 | 0.1567 | Point EDS spectrum | 16% uncertainty, mostly topography. Point EDS spectrum buys 0.09 gain for 0.42 min; next best is Zoomed BSD (0.05 vs 0.09). |

## Accuracy against the correct answer

5 of 5 checks correct; accuracy score 0.986 (1 = exact). Source: truth.json.

| Check | Found | Correct | Error | Factor | Score | Result |
|---|---|---|---|---|---|---|
| AFM offset | 2.1855, -1.3108 | 2.18, -1.31 | 0.0055 µm | 1.002 | 0.9882 | correct |
| EDS offset | -0.7401, 0.5458 | -0.75, 0.56 | 0.0174 µm | 0.9824 | 0.9629 | correct |
| BSD height vs true height | 0.9867 | — | 1.3009 nm | — | 0.9867 | correct |
| AFM after registration vs true height | 0.9991 | — | 0.3307 nm | — | 0.9991 | correct |
| Heavy phase from BSD vs true phase | 0.993 | — | —  | — | 0.993 | correct |

## Notes

- Composition leak corrected: heavier-atom brightness was being read as slope. Fitting AFM ≈ gain·BSD + 3.484·ln(BSD sum) + plane cut the cross-validated RMSE from 2.41 to 1.65.
