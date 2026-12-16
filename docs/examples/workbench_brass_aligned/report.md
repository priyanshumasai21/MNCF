# Workbench report

Created 2026-12-16T21:38:57.038Z. Grid 256 × 256 px over 60 µm (0.2344 µm/px). Composition from BSD A+B+C+D.

## Registration

| Channel | Reference | Offset (µm) | Confidence | r | Note |
|---|---|---|---|---|---|
| SE.tif | BSD slope |∇h| | -0.0052, -0.0121 | 1 | 0.944 |  |
| BSD_A.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_B.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_C.tif | — | 0, 0 | — | — | same scan as the reference |
| BSD_D.tif | — | 0, 0 | — | — | same scan as the reference |
| EDS_Cu.tif | BSD sum | 0.0024, -0.0042 | 1 | 0.738 | contrast inverted vs reference |
| AFM.tif | BSD-derived height | 0.0049, 0.0012 | 1 | 0.986 |  |

## BSD height vs AFM

r = 0.9923, RMSE 0.9874 on 46.635 relief. Agree 90%, Z-biased 2%, AFM needed 8%.

## Next measurements

λ = 0.012 per minute, budget 60 min.

| Rank | Region | Uncertainty | Next | Why |
|---|---|---|---|---|
| 1 | R5 | 0.3133 | AFM frame | 31% uncertainty, mostly composition. AFM frame buys 0.35 gain for 16.7 min; next best is Point EDS spectrum (0.12 vs 0.15). |
| 2 | R11 | 0.3128 | AFM frame | 31% uncertainty, mostly composition. AFM frame buys 0.31 gain for 16.7 min; next best is Point EDS spectrum (0.11 vs 0.11). |
| 3 | R13 | 0.3023 | Point EDS spectrum | 30% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is AFM frame (0.06 vs 0.10). |
| 4 | R9 | 0.2889 | Point EDS spectrum | 29% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is AFM frame (0.08 vs 0.11). |
| 5 | R15 | 0.2867 | Point EDS spectrum | 29% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is AFM frame (0.06 vs 0.11). |
| 6 | R14 | 0.2797 | AFM frame | 28% uncertainty, mostly composition. AFM frame buys 0.34 gain for 16.7 min; next best is Point EDS spectrum (0.13 vs 0.14). |
| 7 | R6 | 0.2562 | Point EDS spectrum | 26% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.11). |
| 8 | R12 | 0.2557 | Point EDS spectrum | 26% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.11). |
| 9 | R7 | 0.2517 | Point EDS spectrum | 25% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.11). |
| 10 | R3 | 0.2508 | Point EDS spectrum | 25% uncertainty, mostly composition. Point EDS spectrum buys 0.14 gain for 0.42 min; next best is AFM frame (0.06 vs 0.13). |
| 11 | R8 | 0.2139 | Point EDS spectrum | 21% uncertainty, mostly composition. Point EDS spectrum buys 0.14 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.13). |
| 12 | R10 | 0.2049 | Point EDS spectrum | 20% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is Zoomed BSD (0.04 vs 0.12). |
| 13 | R16 | 0.1946 | Point EDS spectrum | 19% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.12). |
| 14 | R4 | 0.1761 | AFM frame | 18% uncertainty, mostly BSD-vs-height ambiguity. AFM frame buys 0.33 gain for 16.7 min; next best is Point EDS spectrum (0.02 vs 0.13). |
| 15 | R1 | 0.164 | AFM frame | 16% uncertainty, mostly BSD-vs-height ambiguity. AFM frame buys 0.33 gain for 16.7 min; next best is Zoomed BSD (0.04 vs 0.13). |
| 16 | R2 | 0.162 | Point EDS spectrum | 16% uncertainty, mostly topography. Point EDS spectrum buys 0.09 gain for 0.42 min; next best is Zoomed BSD (0.05 vs 0.09). |

## Accuracy against the correct answer

5 of 5 checks correct; accuracy score 0.9915 (1 = exact). Source: truth.json.

| Check | Found | Correct | Error | Factor | Score | Result |
|---|---|---|---|---|---|---|
| AFM offset | 0.0049, 0.0012 | 0, 0 | 0.0051 µm | — | 0.9892 | correct |
| EDS offset | 0.0024, -0.0042 | 0, 0 | 0.0048 µm | — | 0.9898 | correct |
| BSD height vs true height | 0.9867 | — | 1.3009 nm | — | 0.9867 | correct |
| AFM after registration vs true height | 0.9988 | — | 0.3892 nm | — | 0.9988 | correct |
| Heavy phase from BSD vs true phase | 0.993 | — | —  | — | 0.993 | correct |

## Notes

- Composition leak corrected: heavier-atom brightness was being read as slope. Fitting AFM ≈ gain·BSD + 3.560·ln(BSD sum) + plane cut the cross-validated RMSE from 2.51 to 1.69.
