# Workbench report

Created 2026-12-16T02:28:41.218Z. Grid 256 × 256 px over 60 µm (0.2344 µm/px). Composition from BSD A+B+C+D.

## Registration

| Channel | Reference | Offset (µm) | Confidence | r | Note |
|---|---|---|---|---|---|
| SE.tif | BSD slope |∇h| | -0.0015, -0.0044 | 1 | 0.94 |  |
| BSD_A.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_B.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_C.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_D.tif | — | 0, 0 | — | — | same scan as the reference |
| EDS_Zn.tif | BSD sum | 0.9551, 0.6973 | 1 | 0.738 |  |
| AFM.tif | BSD-derived height | 5.1855, -3.0923 | 1 | 0.974 |  |

## BSD height vs AFM

r = 0.9931, RMSE 0.7682 on 35.01 relief. Agree 90%, Z-biased 1%, AFM needed 9%.

## Next measurements

λ = 0.012 per minute, budget 60 min.

| Rank | Region | Uncertainty | Next | Why |
|---|---|---|---|---|
| 1 | R5 | 0.2762 | Point EDS spectrum | 28% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.10). |
| 2 | R10 | 0.2761 | Point EDS spectrum | 28% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is AFM frame (0.05 vs 0.12). |
| 3 | R3 | 0.2736 | Point EDS spectrum | 27% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is Zoomed BSD (0.04 vs 0.10). |
| 4 | R15 | 0.268 | Point EDS spectrum | 27% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is AFM frame (0.04 vs 0.12). |
| 5 | R2 | 0.264 | Point EDS spectrum | 26% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is AFM frame (0.05 vs 0.12). |
| 6 | R8 | 0.2532 | Point EDS spectrum | 25% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.10). |
| 7 | R6 | 0.2467 | Point EDS spectrum | 25% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.11). |
| 8 | R1 | 0.2427 | Point EDS spectrum | 24% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.12). |
| 9 | R16 | 0.2394 | Point EDS spectrum | 24% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is Zoomed BSD (0.02 vs 0.10). |
| 10 | R12 | 0.2112 | Point EDS spectrum | 21% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is Zoomed BSD (0.04 vs 0.12). |
| 11 | R14 | 0.1854 | Point EDS spectrum | 19% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is Zoomed BSD (0.02 vs 0.12). |
| 12 | R7 | 0.1657 | AFM frame | 17% uncertainty, mostly topography. AFM frame buys 0.32 gain for 16.7 min; next best is Zoomed BSD (0.05 vs 0.12). |
| 13 | R4 | 0.1466 | AFM frame | 15% uncertainty, mostly BSD-vs-height ambiguity. AFM frame buys 0.29 gain for 16.7 min; next best is Zoomed BSD (0.04 vs 0.09). |
| 14 | R13 | 0.1338 | AFM frame | 13% uncertainty, mostly BSD-vs-height ambiguity. AFM frame buys 0.25 gain for 16.7 min; next best is Point EDS spectrum (0.02 vs 0.05). |
| 15 | R11 | 0.1273 | AFM frame | 13% uncertainty, mostly topography. AFM frame buys 0.25 gain for 16.7 min; next best is Zoomed BSD (0.04 vs 0.05). |
| 16 | R9 | 0.0912 | Point EDS spectrum | 9% uncertainty, mostly BSD-vs-height ambiguity. Point EDS spectrum buys 0.02 gain for 0.42 min; next best is Zoomed BSD (0.02 vs 0.02). |

## Notes

- Composition leak corrected: heavier-atom brightness was being read as slope. Fitting AFM ≈ gain·BSD + 2.613·ln(BSD sum) + plane cut the cross-validated RMSE from 1.90 to 1.48.
