# Workbench report

Created 2026-12-16T02:51:50.905Z. Grid 256 × 256 px over 60 µm (0.2344 µm/px). Composition from BSD A+B+C+D.

## Registration

| Channel | Reference | Offset (µm) | Confidence | r | Note |
|---|---|---|---|---|---|
| SE.tif | BSD slope |∇h| | -0.0059, -0.0059 | 1 | 0.945 |  |
| BSD_A.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_B.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_C.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_D.tif | — | 0, 0 | — | — | same scan as the reference |
| EDS_Cu.tif | BSD sum | -0.7515, 0.5713 | 1 | 0.871 | contrast inverted vs reference |
| AFM.tif | BSD-derived height | 2.1724, -1.311 | 1 | 0.985 |  |

## BSD height vs AFM

r = 0.9925, RMSE 0.9519 on 44.132 relief. Agree 90%, Z-biased 1%, AFM needed 8%.

## Next measurements

λ = 0.012 per minute, budget 60 min.

| Rank | Region | Uncertainty | Next | Why |
|---|---|---|---|---|
| 1 | R13 | 0.3085 | Point EDS spectrum | 31% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is AFM frame (0.07 vs 0.10). |
| 2 | R5 | 0.3015 | Point EDS spectrum | 30% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is AFM frame (0.12 vs 0.12). |
| 3 | R11 | 0.301 | Point EDS spectrum | 30% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is AFM frame (0.08 vs 0.11). |
| 4 | R9 | 0.2808 | Point EDS spectrum | 28% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is AFM frame (0.06 vs 0.11). |
| 5 | R15 | 0.2711 | Point EDS spectrum | 27% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is Zoomed BSD (0.04 vs 0.11). |
| 6 | R6 | 0.251 | Point EDS spectrum | 25% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.11). |
| 7 | R7 | 0.2504 | Point EDS spectrum | 25% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.11). |
| 8 | R14 | 0.2492 | Point EDS spectrum | 25% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is AFM frame (0.07 vs 0.13). |
| 9 | R12 | 0.249 | Point EDS spectrum | 25% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is Zoomed BSD (0.02 vs 0.11). |
| 10 | R3 | 0.2259 | Point EDS spectrum | 23% uncertainty, mostly composition. Point EDS spectrum buys 0.14 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.13). |
| 11 | R10 | 0.2035 | Point EDS spectrum | 20% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.12). |
| 12 | R8 | 0.2001 | Point EDS spectrum | 20% uncertainty, mostly composition. Point EDS spectrum buys 0.14 gain for 0.42 min; next best is Zoomed BSD (0.02 vs 0.13). |
| 13 | R16 | 0.1903 | Point EDS spectrum | 19% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.12). |
| 14 | R1 | 0.1781 | AFM frame | 18% uncertainty, mostly BSD-vs-height ambiguity. AFM frame buys 0.35 gain for 16.7 min; next best is Zoomed BSD (0.03 vs 0.15). |
| 15 | R2 | 0.1727 | Point EDS spectrum | 17% uncertainty, mostly topography. Point EDS spectrum buys 0.09 gain for 0.42 min; next best is AFM frame (0.05 vs 0.09). |
| 16 | R4 | 0.1636 | AFM frame | 16% uncertainty, mostly BSD-vs-height ambiguity. AFM frame buys 0.31 gain for 16.7 min; next best is Point EDS spectrum (0.02 vs 0.11). |

## Notes

- Composition leak corrected: heavier-atom brightness was being read as slope. Fitting AFM ≈ gain·BSD + 3.540·ln(BSD sum) + plane cut the cross-validated RMSE from 2.46 to 1.70.
