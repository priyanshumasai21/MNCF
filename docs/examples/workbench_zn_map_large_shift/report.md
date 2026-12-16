# Workbench report

Created 2026-12-16T12:47:42.066Z. Grid 256 × 256 px over 60 µm (0.2344 µm/px). Composition from BSD A+B+C+D.

## Registration

| Channel | Reference | Offset (µm) | Confidence | r | Note |
|---|---|---|---|---|---|
| SE.tif | BSD slope |∇h| | -0.0071, -0.0021 | 1 | 0.939 |  |
| BSD_A.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_B.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_C.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_D.tif | — | 0, 0 | — | — | same scan as the reference |
| EDS_Zn.tif | BSD sum | 0.9966, 0.7003 | 1 | 0.785 |  |
| AFM.tif | BSD-derived height | 5.2008, -3.0974 | 1 | 0.974 |  |

## BSD height vs AFM

r = 0.9932, RMSE 0.7618 on 34.864 relief. Agree 91%, Z-biased 1%, AFM needed 9%.

## Next measurements

λ = 0.012 per minute, budget 60 min.

| Rank | Region | Uncertainty | Next | Why |
|---|---|---|---|---|
| 1 | R5 | 0.2755 | Point EDS spectrum | 28% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.10). |
| 2 | R10 | 0.2744 | Point EDS spectrum | 27% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is AFM frame (0.05 vs 0.12). |
| 3 | R3 | 0.2724 | Point EDS spectrum | 27% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is Zoomed BSD (0.04 vs 0.10). |
| 4 | R15 | 0.2665 | Point EDS spectrum | 27% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is AFM frame (0.04 vs 0.12). |
| 5 | R2 | 0.264 | Point EDS spectrum | 26% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is AFM frame (0.05 vs 0.12). |
| 6 | R8 | 0.2537 | Point EDS spectrum | 25% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.10). |
| 7 | R6 | 0.2456 | Point EDS spectrum | 25% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.11). |
| 8 | R1 | 0.2431 | Point EDS spectrum | 24% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.12). |
| 9 | R16 | 0.2406 | Point EDS spectrum | 24% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is Zoomed BSD (0.02 vs 0.10). |
| 10 | R12 | 0.2133 | Point EDS spectrum | 21% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is AFM frame (0.04 vs 0.12). |
| 11 | R14 | 0.1836 | Point EDS spectrum | 18% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is Zoomed BSD (0.02 vs 0.12). |
| 12 | R7 | 0.166 | AFM frame | 17% uncertainty, mostly topography. AFM frame buys 0.32 gain for 16.7 min; next best is Zoomed BSD (0.05 vs 0.12). |
| 13 | R4 | 0.1484 | AFM frame | 15% uncertainty, mostly BSD-vs-height ambiguity. AFM frame buys 0.29 gain for 16.7 min; next best is Zoomed BSD (0.04 vs 0.09). |
| 14 | R13 | 0.1363 | AFM frame | 14% uncertainty, mostly BSD-vs-height ambiguity. AFM frame buys 0.26 gain for 16.7 min; next best is Point EDS spectrum (0.02 vs 0.06). |
| 15 | R11 | 0.1259 | AFM frame | 13% uncertainty, mostly topography. AFM frame buys 0.25 gain for 16.7 min; next best is Zoomed BSD (0.04 vs 0.05). |
| 16 | R9 | 0.0905 | Point EDS spectrum | 9% uncertainty, mostly BSD-vs-height ambiguity. Point EDS spectrum buys 0.02 gain for 0.42 min; next best is Zoomed BSD (0.02 vs 0.02). |

## Accuracy against the correct answer

5 of 5 checks correct; accuracy score 0.9945 (1 = exact). Source: truth.json.

| Check | Found | Correct | Error | Factor | Score | Result |
|---|---|---|---|---|---|---|
| AFM offset | 5.2008, -3.0974 | 5.2, -3.1 | 0.0028 µm | 0.9999 | 0.9941 | correct |
| EDS offset | 0.9966, 0.7003 | 1, 0.7 | 0.0034 µm | 0.9979 | 0.9927 | correct |
| BSD height vs true height | 0.9904 | — | 0.9384 nm | — | 0.9904 | correct |
| AFM after registration vs true height | 0.9988 | — | 0.323 nm | — | 0.9988 | correct |
| Heavy phase from BSD vs true phase | 0.9966 | — | —  | — | 0.9966 | correct |

## Notes

- Composition leak corrected: heavier-atom brightness was being read as slope. Fitting AFM ≈ gain·BSD + 2.622·ln(BSD sum) + plane cut the cross-validated RMSE from 1.91 to 1.48.
