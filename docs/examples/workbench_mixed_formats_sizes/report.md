# Workbench report

Created 2026-12-16T02:36:22.516Z. Grid 256 × 256 px over 60 µm (0.2344 µm/px). Composition from BSD A+B+C+D.

## Registration

| Channel | Reference | Offset (µm) | Confidence | r | Note |
|---|---|---|---|---|---|
| SE.png | BSD slope |∇h| | 0, 0.0015 | 1 | 0.953 |  |
| BSD_A.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_B.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_C.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_D.tif | — | 0, 0 | — | — | same scan as the reference |
| EDS_Cu.csv | BSD sum | -0.7178, 0.5669 | 1 | 0.902 | contrast inverted vs reference |
| AFM.tif | BSD-derived height | 2.1768, -1.3081 | 1 | 0.97 |  |

## BSD height vs AFM

r = 0.988, RMSE 0.6478 on 25.39 relief. Agree 87%, Z-biased 2%, AFM needed 11%.

## Next measurements

λ = 0.012 per minute, budget 60 min.

| Rank | Region | Uncertainty | Next | Why |
|---|---|---|---|---|
| 1 | R14 | 0.3908 | AFM frame | 39% uncertainty, mostly composition. AFM frame buys 0.42 gain for 16.7 min; next best is Point EDS spectrum (0.11 vs 0.22). |
| 2 | R15 | 0.343 | AFM frame | 34% uncertainty, mostly BSD-vs-height ambiguity. AFM frame buys 0.41 gain for 16.7 min; next best is Point EDS spectrum (0.14 vs 0.21). |
| 3 | R11 | 0.3317 | Point EDS spectrum | 33% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is AFM frame (0.10 vs 0.12). |
| 4 | R10 | 0.309 | Point EDS spectrum | 31% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is AFM frame (0.04 vs 0.12). |
| 5 | R8 | 0.2974 | Point EDS spectrum | 30% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is AFM frame (0.03 vs 0.13). |
| 6 | R13 | 0.2875 | Point EDS spectrum | 29% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.12). |
| 7 | R4 | 0.2783 | Point EDS spectrum | 28% uncertainty, mostly composition. Point EDS spectrum buys 0.14 gain for 0.42 min; next best is AFM frame (0.04 vs 0.14). |
| 8 | R9 | 0.2519 | Point EDS spectrum | 25% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is Zoomed BSD (0.02 vs 0.12). |
| 9 | R7 | 0.2513 | Point EDS spectrum | 25% uncertainty, mostly composition. Point EDS spectrum buys 0.14 gain for 0.42 min; next best is AFM frame (0.07 vs 0.14). |
| 10 | R12 | 0.2424 | Point EDS spectrum | 24% uncertainty, mostly composition. Point EDS spectrum buys 0.14 gain for 0.42 min; next best is Zoomed BSD (0.02 vs 0.13). |
| 11 | R6 | 0.235 | Point EDS spectrum | 23% uncertainty, mostly composition. Point EDS spectrum buys 0.14 gain for 0.42 min; next best is Zoomed BSD (0.04 vs 0.14). |
| 12 | R5 | 0.1541 | Point EDS spectrum | 15% uncertainty, mostly topography. Point EDS spectrum buys 0.07 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.07). |
| 13 | R16 | 0.1209 | AFM frame | 12% uncertainty, mostly BSD-vs-height ambiguity. AFM frame buys 0.24 gain for 16.7 min; next best is Zoomed BSD (0.02 vs 0.04). |
| 14 | R1 | 0.1168 | AFM frame | 12% uncertainty, mostly topography. AFM frame buys 0.24 gain for 16.7 min; next best is Zoomed BSD (0.04 vs 0.04). |
| 15 | R3 | 0.1095 | Zoomed BSD | 11% uncertainty, mostly topography. Zoomed BSD buys 0.05 gain for 1 min; next best is AFM frame (0.02 vs 0.04). |
| 16 | R2 | 0.0705 | Zoomed BSD | 7% uncertainty, mostly topography. Zoomed BSD buys 0.03 gain for 1 min; next best is Point EDS spectrum (0.01 vs 0.02). |

## Notes

- Composition leak corrected: heavier-atom brightness was being read as slope. Fitting AFM ≈ gain·BSD + 3.086·ln(BSD sum) + plane cut the cross-validated RMSE from 1.23 to 0.70.
