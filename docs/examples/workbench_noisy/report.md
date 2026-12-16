# Workbench report

Created 2026-12-16T02:23:31.638Z. Grid 256 × 256 px over 60 µm (0.2344 µm/px). Composition from BSD A+B+C+D.

## Registration

| Channel | Reference | Offset (µm) | Confidence | r | Note |
|---|---|---|---|---|---|
| SE.tif | BSD slope |∇h| | -0.0044, -0.0044 | 1 | 0.748 |  |
| BSD_A.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_B.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_C.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_D.tif | — | 0, 0 | — | — | same scan as the reference |
| EDS_Cu.tif | BSD sum | -0.8188, 0.6973 | 1 | 0.492 | contrast inverted vs reference |
| AFM.tif | BSD-derived height | -1.8955, 2.1782 | 0.956 | 0.898 |  |

## BSD height vs AFM

r = 0.9034, RMSE 2.6012 on 46.022 relief. Agree 91%, Z-biased 1%, AFM needed 8%.

## Next measurements

λ = 0.012 per minute, budget 60 min.

| Rank | Region | Uncertainty | Next | Why |
|---|---|---|---|---|
| 1 | R10 | 0.3045 | Point EDS spectrum | 30% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is AFM frame (0.09 vs 0.12). |
| 2 | R15 | 0.2988 | Point EDS spectrum | 30% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is AFM frame (0.07 vs 0.12). |
| 3 | R4 | 0.2962 | Point EDS spectrum | 30% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is AFM frame (0.06 vs 0.11). |
| 4 | R13 | 0.2952 | Point EDS spectrum | 30% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is AFM frame (0.05 vs 0.11). |
| 5 | R12 | 0.2916 | Point EDS spectrum | 29% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is Zoomed BSD (0.04 vs 0.11). |
| 6 | R7 | 0.2916 | Point EDS spectrum | 29% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is AFM frame (0.06 vs 0.11). |
| 7 | R3 | 0.2906 | Point EDS spectrum | 29% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is AFM frame (0.07 vs 0.11). |
| 8 | R14 | 0.2894 | Point EDS spectrum | 29% uncertainty, mostly composition. Point EDS spectrum buys 0.14 gain for 0.42 min; next best is AFM frame (0.07 vs 0.13). |
| 9 | R16 | 0.2715 | Point EDS spectrum | 27% uncertainty, mostly composition. Point EDS spectrum buys 0.14 gain for 0.42 min; next best is Zoomed BSD (0.04 vs 0.13). |
| 10 | R8 | 0.2435 | Point EDS spectrum | 24% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is AFM frame (0.10 vs 0.12). |
| 11 | R9 | 0.2264 | AFM frame | 23% uncertainty, mostly topography. AFM frame buys 0.32 gain for 16.7 min; next best is Point EDS spectrum (0.10 vs 0.12). |
| 12 | R11 | 0.2235 | Point EDS spectrum | 22% uncertainty, mostly composition. Point EDS spectrum buys 0.15 gain for 0.42 min; next best is Zoomed BSD (0.04 vs 0.15). |
| 13 | R6 | 0.2087 | AFM frame | 21% uncertainty, mostly topography. AFM frame buys 0.30 gain for 16.7 min; next best is Point EDS spectrum (0.10 vs 0.10). |
| 14 | R2 | 0.2059 | Point EDS spectrum | 21% uncertainty, mostly topography. Point EDS spectrum buys 0.10 gain for 0.42 min; next best is AFM frame (0.09 vs 0.10). |
| 15 | R5 | 0.2036 | Point EDS spectrum | 20% uncertainty, mostly topography. Point EDS spectrum buys 0.10 gain for 0.42 min; next best is AFM frame (0.09 vs 0.10). |
| 16 | R1 | 0.1957 | Point EDS spectrum | 20% uncertainty, mostly topography. Point EDS spectrum buys 0.10 gain for 0.42 min; next best is AFM frame (0.07 vs 0.10). |

## Notes

- Composition leak corrected: heavier-atom brightness was being read as slope. Fitting AFM ≈ gain·BSD + 3.082·ln(BSD sum) + plane cut the cross-validated RMSE from 3.46 to 3.21.
