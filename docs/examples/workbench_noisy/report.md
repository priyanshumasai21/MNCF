# Workbench report

Created 2026-12-16T21:39:43.102Z. Grid 256 × 256 px over 60 µm (0.2344 µm/px). Composition from BSD A+B+C+D.

## Registration

| Channel | Reference | Offset (µm) | Confidence | r | Note |
|---|---|---|---|---|---|
| SE.tif | BSD slope |∇h| | -0.0068, -0.0208 | 1 | 0.745 |  |
| BSD_A.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_B.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_C.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_D.tif | — | 0, 0 | — | — | same scan as the reference |
| EDS_Cu.tif | BSD sum | -0.7653, 0.5762 | 1 | 0.566 | contrast inverted vs reference |
| AFM.tif | BSD-derived height | -1.8939, 2.2176 | 0.833 | 0.928 |  |

## BSD height vs AFM

r = 0.932, RMSE 2.182 on 45.56 relief. Agree 91%, Z-biased 1%, AFM needed 8%.

## Next measurements

λ = 0.012 per minute, budget 60 min.

| Rank | Region | Uncertainty | Next | Why |
|---|---|---|---|---|
| 1 | R10 | 0.3241 | AFM frame | 32% uncertainty, mostly composition. AFM frame buys 0.34 gain for 16.7 min; next best is Point EDS spectrum (0.12 vs 0.14). |
| 2 | R14 | 0.3164 | AFM frame | 32% uncertainty, mostly composition. AFM frame buys 0.34 gain for 16.7 min; next best is Point EDS spectrum (0.13 vs 0.14). |
| 3 | R15 | 0.3161 | Point EDS spectrum | 32% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is AFM frame (0.11 vs 0.12). |
| 4 | R4 | 0.3014 | Point EDS spectrum | 30% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is AFM frame (0.07 vs 0.11). |
| 5 | R7 | 0.2994 | Point EDS spectrum | 30% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is AFM frame (0.08 vs 0.11). |
| 6 | R12 | 0.2972 | Point EDS spectrum | 30% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is AFM frame (0.05 vs 0.11). |
| 7 | R3 | 0.2964 | Point EDS spectrum | 30% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is AFM frame (0.09 vs 0.11). |
| 8 | R13 | 0.2955 | Point EDS spectrum | 30% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is AFM frame (0.06 vs 0.11). |
| 9 | R16 | 0.2674 | Point EDS spectrum | 27% uncertainty, mostly composition. Point EDS spectrum buys 0.14 gain for 0.42 min; next best is Zoomed BSD (0.04 vs 0.13). |
| 10 | R8 | 0.2555 | AFM frame | 26% uncertainty, mostly topography. AFM frame buys 0.33 gain for 16.7 min; next best is Point EDS spectrum (0.12 vs 0.13). |
| 11 | R11 | 0.2388 | Point EDS spectrum | 24% uncertainty, mostly composition. Point EDS spectrum buys 0.15 gain for 0.42 min; next best is AFM frame (0.06 vs 0.15). |
| 12 | R9 | 0.234 | AFM frame | 23% uncertainty, mostly topography. AFM frame buys 0.34 gain for 16.7 min; next best is Point EDS spectrum (0.10 vs 0.14). |
| 13 | R2 | 0.2182 | AFM frame | 22% uncertainty, mostly topography. AFM frame buys 0.32 gain for 16.7 min; next best is Point EDS spectrum (0.10 vs 0.12). |
| 14 | R6 | 0.2081 | AFM frame | 21% uncertainty, mostly topography. AFM frame buys 0.30 gain for 16.7 min; next best is Point EDS spectrum (0.10 vs 0.10). |
| 15 | R5 | 0.2043 | Point EDS spectrum | 20% uncertainty, mostly topography. Point EDS spectrum buys 0.10 gain for 0.42 min; next best is AFM frame (0.09 vs 0.10). |
| 16 | R1 | 0.1925 | Point EDS spectrum | 19% uncertainty, mostly topography. Point EDS spectrum buys 0.10 gain for 0.42 min; next best is AFM frame (0.07 vs 0.10). |

## Accuracy against the correct answer

5 of 5 checks correct; accuracy score 0.9665 (1 = exact). Source: truth.json.

| Check | Found | Correct | Error | Factor | Score | Result |
|---|---|---|---|---|---|---|
| AFM offset | -1.8939, 2.2176 | -1.9, 2.2 | 0.0187 µm | 1.0032 | 0.9602 | correct |
| EDS offset | -0.7653, 0.5762 | -0.75, 0.56 | 0.0223 µm | 1.0234 | 0.9525 | correct |
| BSD height vs true height | 0.9801 | — | 1.1107 nm | — | 0.9801 | correct |
| AFM after registration vs true height | 0.9448 | — | 1.8631 nm | — | 0.9448 | correct |
| Heavy phase from BSD vs true phase | 0.9947 | — | —  | — | 0.9947 | correct |

## Notes

- Composition leak corrected: heavier-atom brightness was being read as slope. Fitting AFM ≈ gain·BSD + 2.656·ln(BSD sum) + plane cut the cross-validated RMSE from 2.81 to 2.62.
