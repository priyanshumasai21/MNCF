# Workbench report

Created 2026-12-16T21:39:20.070Z. Grid 256 × 256 px over 60 µm (0.2344 µm/px). Composition from BSD A+B+C+D.

## Registration

| Channel | Reference | Offset (µm) | Confidence | r | Note |
|---|---|---|---|---|---|
| SE.png | BSD slope |∇h| | 0.0015, 0.0016 | 1 | 0.952 |  |
| BSD_A.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_B.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_C.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_D.tif | — | 0, 0 | — | — | same scan as the reference |
| EDS_Cu.csv | BSD sum | -0.7442, 0.5654 | 1 | 0.917 | contrast inverted vs reference |
| AFM.tif | BSD-derived height | 2.182, -1.3106 | 1 | 0.974 |  |

## BSD height vs AFM

r = 0.9916, RMSE 0.5405 on 25.39 relief. Agree 89%, Z-biased 1%, AFM needed 10%.

## Next measurements

λ = 0.012 per minute, budget 60 min.

| Rank | Region | Uncertainty | Next | Why |
|---|---|---|---|---|
| 1 | R14 | 0.4002 | AFM frame | 40% uncertainty, mostly composition. AFM frame buys 0.44 gain for 16.7 min; next best is Point EDS spectrum (0.11 vs 0.24). |
| 2 | R15 | 0.3479 | AFM frame | 35% uncertainty, mostly BSD-vs-height ambiguity. AFM frame buys 0.42 gain for 16.7 min; next best is Point EDS spectrum (0.14 vs 0.22). |
| 3 | R11 | 0.3304 | Point EDS spectrum | 33% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is AFM frame (0.10 vs 0.12). |
| 4 | R10 | 0.3105 | Point EDS spectrum | 31% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is AFM frame (0.05 vs 0.12). |
| 5 | R8 | 0.2793 | Point EDS spectrum | 28% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is Zoomed BSD (0.02 vs 0.13). |
| 6 | R4 | 0.273 | Point EDS spectrum | 27% uncertainty, mostly composition. Point EDS spectrum buys 0.14 gain for 0.42 min; next best is AFM frame (0.03 vs 0.14). |
| 7 | R13 | 0.2706 | Point EDS spectrum | 27% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is Zoomed BSD (0.04 vs 0.12). |
| 8 | R9 | 0.2445 | Point EDS spectrum | 24% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.12). |
| 9 | R12 | 0.2355 | Point EDS spectrum | 24% uncertainty, mostly composition. Point EDS spectrum buys 0.14 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.13). |
| 10 | R7 | 0.2267 | Point EDS spectrum | 23% uncertainty, mostly composition. Point EDS spectrum buys 0.14 gain for 0.42 min; next best is Zoomed BSD (0.05 vs 0.14). |
| 11 | R6 | 0.2264 | Point EDS spectrum | 23% uncertainty, mostly composition. Point EDS spectrum buys 0.14 gain for 0.42 min; next best is Zoomed BSD (0.04 vs 0.14). |
| 12 | R5 | 0.1695 | Point EDS spectrum | 17% uncertainty, mostly topography. Point EDS spectrum buys 0.07 gain for 0.42 min; next best is AFM frame (0.07 vs 0.07). |
| 13 | R1 | 0.1681 | AFM frame | 17% uncertainty, mostly BSD-vs-height ambiguity. AFM frame buys 0.35 gain for 16.7 min; next best is Zoomed BSD (0.05 vs 0.15). |
| 14 | R16 | 0.1497 | AFM frame | 15% uncertainty, mostly BSD-vs-height ambiguity. AFM frame buys 0.30 gain for 16.7 min; next best is Zoomed BSD (0.03 vs 0.10). |
| 15 | R3 | 0.0871 | Zoomed BSD | 9% uncertainty, mostly topography. Zoomed BSD buys 0.05 gain for 1 min; next best is Point EDS spectrum (0.02 vs 0.04). |
| 16 | R2 | 0.0594 | Zoomed BSD | 6% uncertainty, mostly topography. Zoomed BSD buys 0.03 gain for 1 min; next best is Point EDS spectrum (0.01 vs 0.02). |

## Accuracy against the correct answer

5 of 5 checks correct; accuracy score 0.9899 (1 = exact). Source: truth.json.

| Check | Found | Correct | Error | Factor | Score | Result |
|---|---|---|---|---|---|---|
| AFM offset | 2.182, -1.3106 | 2.18, -1.31 | 0.0021 µm | 1.0008 | 0.9955 | correct |
| EDS offset | -0.7442, 0.5654 | -0.75, 0.56 | 0.0079 µm | 0.9985 | 0.9831 | correct |
| BSD height vs true height | 0.9738 | — | 0.9878 nm | — | 0.9738 | correct |
| AFM after registration vs true height | 0.9982 | — | 0.2551 nm | — | 0.9982 | correct |
| Heavy phase from BSD vs true phase | 0.9992 | — | —  | — | 0.9992 | correct |

## Notes

- Composition leak corrected: heavier-atom brightness was being read as slope. Fitting AFM ≈ gain·BSD + 3.075·ln(BSD sum) + plane cut the cross-validated RMSE from 1.20 to 0.64.
