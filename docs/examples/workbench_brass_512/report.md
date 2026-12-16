# Workbench report

Created 2026-12-16T21:38:45.517Z. Grid 256 × 256 px over 60 µm (0.2344 µm/px). Composition from BSD A+B+C+D.

## Registration

| Channel | Reference | Offset (µm) | Confidence | r | Note |
|---|---|---|---|---|---|
| SE.tif | BSD slope |∇h| | -0.0031, -0.0126 | 1 | 0.778 |  |
| BSD_A.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_B.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_C.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_D.tif | — | 0, 0 | — | — | same scan as the reference |
| EDS_Cu.tif | BSD sum | -0.7499, 0.553 | 1 | 0.957 | contrast inverted vs reference |
| AFM_height.tif | BSD-derived height | 2.184, -1.3087 | 0.553 | 0.984 |  |

## BSD height vs AFM

r = 0.9915, RMSE 1.4129 on 54.283 relief. Agree 89%, Z-biased 1%, AFM needed 10%.

## Next measurements

λ = 0.012 per minute, budget 60 min.

| Rank | Region | Uncertainty | Next | Why |
|---|---|---|---|---|
| 1 | R16 | 0.495 | AFM frame | 49% uncertainty, mostly BSD-vs-height ambiguity. AFM frame buys 0.69 gain for 16.7 min; next best is FIRE mechanical map (0.16 vs 0.49). |
| 2 | R13 | 0.4568 | AFM frame | 46% uncertainty, mostly BSD-vs-height ambiguity. AFM frame buys 0.69 gain for 16.7 min; next best is Point EDS spectrum (0.13 vs 0.49). |
| 3 | R1 | 0.4101 | AFM frame | 41% uncertainty, mostly topography. AFM frame buys 0.59 gain for 16.7 min; next best is Point EDS spectrum (0.13 vs 0.39). |
| 4 | R5 | 0.3876 | AFM frame | 39% uncertainty, mostly composition. AFM frame buys 0.46 gain for 16.7 min; next best is Point EDS spectrum (0.11 vs 0.26). |
| 5 | R11 | 0.3783 | AFM frame | 38% uncertainty, mostly topography. AFM frame buys 0.46 gain for 16.7 min; next best is Point EDS spectrum (0.11 vs 0.26). |
| 6 | R15 | 0.3503 | AFM frame | 35% uncertainty, mostly composition. AFM frame buys 0.39 gain for 16.7 min; next best is Point EDS spectrum (0.11 vs 0.19). |
| 7 | R7 | 0.3477 | AFM frame | 35% uncertainty, mostly topography. AFM frame buys 0.43 gain for 16.7 min; next best is Point EDS spectrum (0.12 vs 0.23). |
| 8 | R2 | 0.3382 | AFM frame | 34% uncertainty, mostly composition. AFM frame buys 0.40 gain for 16.7 min; next best is Point EDS spectrum (0.12 vs 0.20). |
| 9 | R6 | 0.3228 | AFM frame | 32% uncertainty, mostly composition. AFM frame buys 0.35 gain for 16.7 min; next best is Point EDS spectrum (0.11 vs 0.15). |
| 10 | R8 | 0.3124 | AFM frame | 31% uncertainty, mostly composition. AFM frame buys 0.38 gain for 16.7 min; next best is Point EDS spectrum (0.13 vs 0.18). |
| 11 | R12 | 0.3101 | AFM frame | 31% uncertainty, mostly composition. AFM frame buys 0.34 gain for 16.7 min; next best is Point EDS spectrum (0.12 vs 0.14). |
| 12 | R9 | 0.2812 | Point EDS spectrum | 28% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is Zoomed BSD (0.06 vs 0.11). |
| 13 | R10 | 0.2797 | Point EDS spectrum | 28% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is AFM frame (0.11 vs 0.13). |
| 14 | R4 | 0.26 | Point EDS spectrum | 26% uncertainty, mostly composition. Point EDS spectrum buys 0.14 gain for 0.42 min; next best is AFM frame (0.08 vs 0.13). |
| 15 | R14 | 0.2506 | AFM frame | 25% uncertainty, mostly topography. AFM frame buys 0.55 gain for 16.7 min; next best is Zoomed BSD (0.12 vs 0.35). |
| 16 | R3 | 0.2385 | AFM frame | 24% uncertainty, mostly topography. AFM frame buys 0.36 gain for 16.7 min; next best is Point EDS spectrum (0.11 vs 0.16). |

## Accuracy against the correct answer

5 of 5 checks correct; accuracy score 0.9915 (1 = exact). Source: truth.json.

| Check | Found | Correct | Error | Factor | Score | Result |
|---|---|---|---|---|---|---|
| AFM offset | 2.184, -1.3087 | 2.18, -1.31 | 0.0042 µm | 1.0011 | 0.991 | correct |
| EDS offset | -0.7499, 0.553 | -0.75, 0.56 | 0.007 µm | 0.9954 | 0.9851 | correct |
| BSD height vs true height | 0.9845 | — | 1.892 nm | — | 0.9845 | correct |
| AFM after registration vs true height | 0.9998 | — | 0.2272 nm | — | 0.9998 | correct |
| Heavy phase from BSD vs true phase | 0.997 | — | —  | — | 0.997 | correct |

## Notes

- Composition leak corrected: heavier-atom brightness was being read as slope. Fitting AFM ≈ gain·BSD + 3.985·ln(BSD sum) + plane cut the cross-validated RMSE from 3.12 to 2.60.
