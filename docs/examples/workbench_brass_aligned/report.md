# Workbench report

Created 2026-12-16T02:59:38.271Z. Grid 256 × 256 px over 60 µm (0.2344 µm/px). Composition from BSD A+B+C+D.

## Registration

| Channel | Reference | Offset (µm) | Confidence | r | Note |
|---|---|---|---|---|---|
| SE.tif | BSD slope |∇h| | -0.0059, -0.0059 | 1 | 0.945 |  |
| BSD_A.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_B.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_C.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_D.tif | — | 0, 0 | — | — | same scan as the reference |
| EDS_Cu.tif | BSD sum | 0.0029, -0.0015 | 1 | 0.735 | contrast inverted vs reference |
| AFM.tif | BSD-derived height | 0, -0.0029 | 1 | 0.986 |  |

## BSD height vs AFM

r = 0.9926, RMSE 0.9746 on 46.733 relief. Agree 91%, Z-biased 1%, AFM needed 8%.

## Next measurements

λ = 0.012 per minute, budget 60 min.

| Rank | Region | Uncertainty | Next | Why |
|---|---|---|---|---|
| 1 | R5 | 0.303 | Point EDS spectrum | 30% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is AFM frame (0.12 vs 0.12). |
| 2 | R11 | 0.3001 | Point EDS spectrum | 30% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is AFM frame (0.08 vs 0.11). |
| 3 | R13 | 0.2864 | Point EDS spectrum | 29% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is AFM frame (0.03 vs 0.10). |
| 4 | R9 | 0.2744 | Point EDS spectrum | 27% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is AFM frame (0.05 vs 0.11). |
| 5 | R15 | 0.2706 | Point EDS spectrum | 27% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is Zoomed BSD (0.04 vs 0.11). |
| 6 | R14 | 0.2562 | Point EDS spectrum | 26% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is AFM frame (0.08 vs 0.13). |
| 7 | R6 | 0.2519 | Point EDS spectrum | 25% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.11). |
| 8 | R12 | 0.2512 | Point EDS spectrum | 25% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is Zoomed BSD (0.02 vs 0.11). |
| 9 | R7 | 0.2474 | Point EDS spectrum | 25% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.11). |
| 10 | R3 | 0.2348 | Point EDS spectrum | 23% uncertainty, mostly composition. Point EDS spectrum buys 0.14 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.13). |
| 11 | R8 | 0.2025 | Point EDS spectrum | 20% uncertainty, mostly composition. Point EDS spectrum buys 0.14 gain for 0.42 min; next best is Zoomed BSD (0.02 vs 0.13). |
| 12 | R10 | 0.2012 | Point EDS spectrum | 20% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.12). |
| 13 | R16 | 0.1895 | Point EDS spectrum | 19% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.12). |
| 14 | R4 | 0.1615 | AFM frame | 16% uncertainty, mostly BSD-vs-height ambiguity. AFM frame buys 0.30 gain for 16.7 min; next best is Point EDS spectrum (0.02 vs 0.10). |
| 15 | R2 | 0.1609 | Point EDS spectrum | 16% uncertainty, mostly topography. Point EDS spectrum buys 0.09 gain for 0.42 min; next best is Zoomed BSD (0.05 vs 0.09). |
| 16 | R1 | 0.1566 | AFM frame | 16% uncertainty, mostly BSD-vs-height ambiguity. AFM frame buys 0.31 gain for 16.7 min; next best is Zoomed BSD (0.03 vs 0.11). |

## Notes

- Composition leak corrected: heavier-atom brightness was being read as slope. Fitting AFM ≈ gain·BSD + 3.609·ln(BSD sum) + plane cut the cross-validated RMSE from 2.52 to 1.66.
