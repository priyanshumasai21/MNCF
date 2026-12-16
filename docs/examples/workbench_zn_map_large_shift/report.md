# Workbench report

Created 2026-12-16T21:40:06.140Z. Grid 256 × 256 px over 60 µm (0.2344 µm/px). Composition from BSD A+B+C+D.

## Registration

| Channel | Reference | Offset (µm) | Confidence | r | Note |
|---|---|---|---|---|---|
| SE.tif | BSD slope |∇h| | -0.0071, -0.0021 | 1 | 0.939 |  |
| BSD_A.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_B.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_C.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_D.tif | — | 0, 0 | — | — | same scan as the reference |
| EDS_Zn.tif | BSD sum | 0.9987, 0.7092 | 1 | 0.791 |  |
| AFM.tif | BSD-derived height | 5.2023, -3.095 | 0.909 | 0.975 |  |

## BSD height vs AFM

r = 0.9945, RMSE 0.6847 on 34.87 relief. Agree 91%, Z-biased 1%, AFM needed 8%.

## Next measurements

λ = 0.012 per minute, budget 60 min.

| Rank | Region | Uncertainty | Next | Why |
|---|---|---|---|---|
| 1 | R10 | 0.2984 | Point EDS spectrum | 30% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is AFM frame (0.10 vs 0.12). |
| 2 | R5 | 0.2918 | Point EDS spectrum | 29% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is AFM frame (0.05 vs 0.10). |
| 3 | R3 | 0.2912 | Point EDS spectrum | 29% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is AFM frame (0.06 vs 0.10). |
| 4 | R2 | 0.2871 | Point EDS spectrum | 29% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is AFM frame (0.10 vs 0.12). |
| 5 | R15 | 0.28 | Point EDS spectrum | 28% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is AFM frame (0.07 vs 0.12). |
| 6 | R6 | 0.2649 | Point EDS spectrum | 26% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is Zoomed BSD (0.04 vs 0.11). |
| 7 | R8 | 0.2554 | Point EDS spectrum | 26% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.10). |
| 8 | R1 | 0.2477 | Point EDS spectrum | 25% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is Zoomed BSD (0.04 vs 0.12). |
| 9 | R16 | 0.2409 | Point EDS spectrum | 24% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.10). |
| 10 | R12 | 0.2123 | Point EDS spectrum | 21% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is Zoomed BSD (0.05 vs 0.12). |
| 11 | R14 | 0.1994 | Point EDS spectrum | 20% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.12). |
| 12 | R7 | 0.1806 | AFM frame | 18% uncertainty, mostly topography. AFM frame buys 0.35 gain for 16.7 min; next best is Zoomed BSD (0.07 vs 0.15). |
| 13 | R4 | 0.1567 | AFM frame | 16% uncertainty, mostly topography. AFM frame buys 0.32 gain for 16.7 min; next best is Zoomed BSD (0.05 vs 0.12). |
| 14 | R13 | 0.1499 | AFM frame | 15% uncertainty, mostly BSD-vs-height ambiguity. AFM frame buys 0.29 gain for 16.7 min; next best is Zoomed BSD (0.03 vs 0.09). |
| 15 | R11 | 0.1318 | AFM frame | 13% uncertainty, mostly topography. AFM frame buys 0.27 gain for 16.7 min; next best is Zoomed BSD (0.05 vs 0.07). |
| 16 | R9 | 0.1084 | Zoomed BSD | 11% uncertainty, mostly BSD-vs-height ambiguity. Zoomed BSD buys 0.04 gain for 1 min; next best is Point EDS spectrum (0.02 vs 0.03). |

## Accuracy against the correct answer

5 of 5 checks correct; accuracy score 0.991 (1 = exact). Source: truth.json.

| Check | Found | Correct | Error | Factor | Score | Result |
|---|---|---|---|---|---|---|
| AFM offset | 5.2023, -3.095 | 5.2, -3.1 | 0.0055 µm | 0.9999 | 0.9882 | correct |
| EDS offset | 0.9987, 0.7092 | 1, 0.7 | 0.0093 µm | 1.0035 | 0.9802 | correct |
| BSD height vs true height | 0.9906 | — | 0.9297 nm | — | 0.9906 | correct |
| AFM after registration vs true height | 0.9988 | — | 0.3238 nm | — | 0.9988 | correct |
| Heavy phase from BSD vs true phase | 0.9971 | — | —  | — | 0.9971 | correct |

## Notes

- Composition leak corrected: heavier-atom brightness was being read as slope. Fitting AFM ≈ gain·BSD + 2.530·ln(BSD sum) + plane cut the cross-validated RMSE from 1.77 to 1.29.
