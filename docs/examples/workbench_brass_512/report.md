# Workbench report

Created 2026-12-16T01:54:25.031Z. Grid 256 × 256 px over 60 µm (0.2344 µm/px). Composition from BSD A+B+C+D.

## Registration

| Channel | Reference | Offset (µm) | Confidence | r | Note |
|---|---|---|---|---|---|
| SE.tif | BSD slope |∇h| | -0.0117, -0.0044 | 1 | 0.778 |  |
| BSD_A.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_B.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_C.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_D.tif | — | 0, 0 | — | — | same scan as the reference |
| EDS_Cu.tif | BSD sum | -0.7397, 0.5479 | 1 | 0.954 | contrast inverted vs reference |
| AFM_height.tif | BSD-derived height | 2.1812, -1.3066 | 0.648 | 0.984 |  |

## BSD height vs AFM

r = 0.9911, RMSE 1.4411 on 54.318 relief. Agree 91%, Z-biased 1%, AFM needed 9%.

## Next measurements

λ = 0.012 per minute, budget 60 min.

| Rank | Region | Uncertainty | Next | Why |
|---|---|---|---|---|
| 1 | R16 | 0.4462 | AFM frame | 45% uncertainty, mostly BSD-vs-height ambiguity. AFM frame buys 0.59 gain for 16.7 min; next best is Point EDS spectrum (0.11 vs 0.39). |
| 2 | R13 | 0.397 | AFM frame | 40% uncertainty, mostly BSD-vs-height ambiguity. AFM frame buys 0.56 gain for 16.7 min; next best is Point EDS spectrum (0.13 vs 0.36). |
| 3 | R1 | 0.3703 | AFM frame | 37% uncertainty, mostly topography. AFM frame buys 0.50 gain for 16.7 min; next best is Point EDS spectrum (0.13 vs 0.30). |
| 4 | R5 | 0.3474 | AFM frame | 35% uncertainty, mostly composition. AFM frame buys 0.37 gain for 16.7 min; next best is Point EDS spectrum (0.11 vs 0.17). |
| 5 | R11 | 0.3424 | AFM frame | 34% uncertainty, mostly composition. AFM frame buys 0.37 gain for 16.7 min; next best is Point EDS spectrum (0.11 vs 0.17). |
| 6 | R15 | 0.3188 | AFM frame | 32% uncertainty, mostly composition. AFM frame buys 0.32 gain for 16.7 min; next best is Point EDS spectrum (0.11 vs 0.12). |
| 7 | R7 | 0.3121 | AFM frame | 31% uncertainty, mostly composition. AFM frame buys 0.34 gain for 16.7 min; next best is Point EDS spectrum (0.12 vs 0.14). |
| 8 | R2 | 0.3063 | AFM frame | 31% uncertainty, mostly composition. AFM frame buys 0.33 gain for 16.7 min; next best is Point EDS spectrum (0.12 vs 0.13). |
| 9 | R6 | 0.2958 | Point EDS spectrum | 30% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is AFM frame (0.09 vs 0.11). |
| 10 | R12 | 0.2878 | Point EDS spectrum | 29% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is AFM frame (0.09 vs 0.12). |
| 11 | R8 | 0.2846 | Point EDS spectrum | 28% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is AFM frame (0.12 vs 0.13). |
| 12 | R9 | 0.2699 | Point EDS spectrum | 27% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is Zoomed BSD (0.05 vs 0.11). |
| 13 | R10 | 0.2635 | Point EDS spectrum | 26% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is AFM frame (0.07 vs 0.13). |
| 14 | R4 | 0.2331 | Point EDS spectrum | 23% uncertainty, mostly composition. Point EDS spectrum buys 0.14 gain for 0.42 min; next best is Zoomed BSD (0.05 vs 0.13). |
| 15 | R3 | 0.2118 | Point EDS spectrum | 21% uncertainty, mostly topography. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is AFM frame (0.09 vs 0.11). |
| 16 | R14 | 0.2098 | AFM frame | 21% uncertainty, mostly topography. AFM frame buys 0.45 gain for 16.7 min; next best is Zoomed BSD (0.09 vs 0.25). |

## Notes

- Composition leak corrected: heavier-atom brightness was being read as slope. Fitting AFM ≈ gain·BSD + 4.013·ln(BSD sum) + plane cut the cross-validated RMSE from 3.23 to 2.71.
