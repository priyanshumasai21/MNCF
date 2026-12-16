# Workbench report

Created 2026-12-16T12:43:37.333Z. Grid 256 × 256 px over 60 µm (0.2344 µm/px). Composition from BSD A+B+C+D.

## Registration

| Channel | Reference | Offset (µm) | Confidence | r | Note |
|---|---|---|---|---|---|
| SE.tif | BSD slope |∇h| | -0.0068, -0.0208 | 1 | 0.745 |  |
| BSD_A.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_B.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_C.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_D.tif | — | 0, 0 | — | — | same scan as the reference |
| EDS_Cu.tif | BSD sum | -0.8203, 0.6958 | 1 | 0.494 | contrast inverted vs reference |
| AFM.tif | BSD-derived height | -1.8975, 2.2106 | 0.956 | 0.906 |  |

## BSD height vs AFM

r = 0.9112, RMSE 2.4772 on 45.279 relief. Agree 91%, Z-biased 1%, AFM needed 8%.

## Next measurements

λ = 0.012 per minute, budget 60 min.

| Rank | Region | Uncertainty | Next | Why |
|---|---|---|---|---|
| 1 | R10 | 0.3035 | Point EDS spectrum | 30% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is AFM frame (0.09 vs 0.12). |
| 2 | R15 | 0.3001 | Point EDS spectrum | 30% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is AFM frame (0.07 vs 0.12). |
| 3 | R4 | 0.2971 | Point EDS spectrum | 30% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is AFM frame (0.06 vs 0.11). |
| 4 | R13 | 0.2938 | Point EDS spectrum | 29% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is AFM frame (0.05 vs 0.11). |
| 5 | R3 | 0.2926 | Point EDS spectrum | 29% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is AFM frame (0.08 vs 0.11). |
| 6 | R7 | 0.2926 | Point EDS spectrum | 29% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is AFM frame (0.06 vs 0.11). |
| 7 | R12 | 0.2905 | Point EDS spectrum | 29% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is Zoomed BSD (0.04 vs 0.11). |
| 8 | R14 | 0.2898 | Point EDS spectrum | 29% uncertainty, mostly composition. Point EDS spectrum buys 0.14 gain for 0.42 min; next best is AFM frame (0.07 vs 0.13). |
| 9 | R16 | 0.2714 | Point EDS spectrum | 27% uncertainty, mostly composition. Point EDS spectrum buys 0.14 gain for 0.42 min; next best is Zoomed BSD (0.04 vs 0.13). |
| 10 | R8 | 0.2431 | Point EDS spectrum | 24% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is AFM frame (0.10 vs 0.12). |
| 11 | R9 | 0.2265 | AFM frame | 23% uncertainty, mostly topography. AFM frame buys 0.32 gain for 16.7 min; next best is Point EDS spectrum (0.10 vs 0.12). |
| 12 | R11 | 0.2251 | Point EDS spectrum | 23% uncertainty, mostly composition. Point EDS spectrum buys 0.15 gain for 0.42 min; next best is Zoomed BSD (0.04 vs 0.15). |
| 13 | R6 | 0.2089 | AFM frame | 21% uncertainty, mostly topography. AFM frame buys 0.30 gain for 16.7 min; next best is Point EDS spectrum (0.10 vs 0.10). |
| 14 | R2 | 0.2069 | Point EDS spectrum | 21% uncertainty, mostly topography. Point EDS spectrum buys 0.10 gain for 0.42 min; next best is AFM frame (0.09 vs 0.10). |
| 15 | R5 | 0.2012 | Point EDS spectrum | 20% uncertainty, mostly topography. Point EDS spectrum buys 0.10 gain for 0.42 min; next best is AFM frame (0.09 vs 0.10). |
| 16 | R1 | 0.1971 | Point EDS spectrum | 20% uncertainty, mostly topography. Point EDS spectrum buys 0.10 gain for 0.42 min; next best is AFM frame (0.08 vs 0.10). |

## Accuracy against the correct answer

5 of 5 checks correct; accuracy score 0.9066 (1 = exact). Source: truth.json.

| Check | Found | Correct | Error | Factor | Score | Result |
|---|---|---|---|---|---|---|
| AFM offset | -1.8975, 2.2106 | -1.9, 2.2 | 0.0109 µm | 1.0022 | 0.9768 | correct |
| EDS offset | -0.8203, 0.6958 | -0.75, 0.56 | 0.1529 µm | 1.1492 | 0.6738 | correct |
| BSD height vs true height | 0.9576 | — | 1.6103 nm | — | 0.9576 | correct |
| AFM after registration vs true height | 0.9457 | — | 1.8488 nm | — | 0.9457 | correct |
| Heavy phase from BSD vs true phase | 0.9789 | — | —  | — | 0.9789 | correct |

## Notes

- Composition leak corrected: heavier-atom brightness was being read as slope. Fitting AFM ≈ gain·BSD + 3.047·ln(BSD sum) + plane cut the cross-validated RMSE from 3.37 to 3.12.
