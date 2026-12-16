# Workbench report

Created 2026-12-16T12:43:07.250Z. Grid 256 × 256 px over 60 µm (0.2344 µm/px). Composition from BSD A+B+C+D.

## Registration

| Channel | Reference | Offset (µm) | Confidence | r | Note |
|---|---|---|---|---|---|
| SE.tif | BSD slope |∇h| | -0.0052, -0.0121 | 1 | 0.944 |  |
| BSD_A.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_B.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_C.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_D.tif | — | 0, 0 | — | — | same scan as the reference |
| EDS_Cu.tif | BSD sum | -0.7453, 0.5463 | 1 | 0.856 | contrast inverted vs reference |
| AFM.tif | BSD-derived height | 2.1827, -1.3091 | 1 | 0.985 |  |

## BSD height vs AFM

r = 0.9925, RMSE 0.951 on 44.135 relief. Agree 90%, Z-biased 2%, AFM needed 8%.

## Next measurements

λ = 0.012 per minute, budget 60 min.

| Rank | Region | Uncertainty | Next | Why |
|---|---|---|---|---|
| 1 | R13 | 0.307 | Point EDS spectrum | 31% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is AFM frame (0.07 vs 0.10). |
| 2 | R11 | 0.3015 | Point EDS spectrum | 30% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is AFM frame (0.08 vs 0.11). |
| 3 | R5 | 0.3015 | Point EDS spectrum | 30% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is AFM frame (0.12 vs 0.12). |
| 4 | R9 | 0.2802 | Point EDS spectrum | 28% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is AFM frame (0.06 vs 0.11). |
| 5 | R15 | 0.2711 | Point EDS spectrum | 27% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is Zoomed BSD (0.04 vs 0.11). |
| 6 | R6 | 0.2507 | Point EDS spectrum | 25% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.11). |
| 7 | R7 | 0.2504 | Point EDS spectrum | 25% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.11). |
| 8 | R14 | 0.2502 | Point EDS spectrum | 25% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is AFM frame (0.07 vs 0.13). |
| 9 | R12 | 0.2495 | Point EDS spectrum | 25% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is Zoomed BSD (0.02 vs 0.11). |
| 10 | R3 | 0.2266 | Point EDS spectrum | 23% uncertainty, mostly composition. Point EDS spectrum buys 0.14 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.13). |
| 11 | R10 | 0.2038 | Point EDS spectrum | 20% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.12). |
| 12 | R8 | 0.2009 | Point EDS spectrum | 20% uncertainty, mostly composition. Point EDS spectrum buys 0.14 gain for 0.42 min; next best is Zoomed BSD (0.02 vs 0.13). |
| 13 | R16 | 0.1897 | Point EDS spectrum | 19% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.12). |
| 14 | R1 | 0.1787 | AFM frame | 18% uncertainty, mostly BSD-vs-height ambiguity. AFM frame buys 0.35 gain for 16.7 min; next best is Zoomed BSD (0.03 vs 0.15). |
| 15 | R2 | 0.1732 | Point EDS spectrum | 17% uncertainty, mostly topography. Point EDS spectrum buys 0.09 gain for 0.42 min; next best is AFM frame (0.05 vs 0.09). |
| 16 | R4 | 0.1636 | AFM frame | 16% uncertainty, mostly BSD-vs-height ambiguity. AFM frame buys 0.31 gain for 16.7 min; next best is Point EDS spectrum (0.02 vs 0.11). |

## Accuracy against the correct answer

5 of 5 checks correct; accuracy score 0.9885 (1 = exact). Source: truth.json.

| Check | Found | Correct | Error | Factor | Score | Result |
|---|---|---|---|---|---|---|
| AFM offset | 2.1827, -1.3091 | 2.18, -1.31 | 0.0029 µm | 1.0007 | 0.9939 | correct |
| EDS offset | -0.7453, 0.5463 | -0.75, 0.56 | 0.0145 µm | 0.9872 | 0.9691 | correct |
| BSD height vs true height | 0.9868 | — | 1.2953 nm | — | 0.9868 | correct |
| AFM after registration vs true height | 0.9991 | — | 0.3304 nm | — | 0.9991 | correct |
| Heavy phase from BSD vs true phase | 0.9935 | — | —  | — | 0.9935 | correct |

## Notes

- Composition leak corrected: heavier-atom brightness was being read as slope. Fitting AFM ≈ gain·BSD + 3.543·ln(BSD sum) + plane cut the cross-validated RMSE from 2.46 to 1.70.
