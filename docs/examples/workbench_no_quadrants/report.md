# Workbench report

Created 2026-12-16T21:39:31.589Z. Grid 256 × 256 px over 60 µm (0.2344 µm/px). Composition from BSD.npy.

## Registration

| Channel | Reference | Offset (µm) | Confidence | r | Note |
|---|---|---|---|---|---|
| SE.npy | BSD.npy | 0.1392, 0.1245 | 0.513 | 0.113 | images look different: check by eye |
| BSD.npy | — | 0, 0 | — | — | reference |
| EDS_Cu.npy | BSD.npy | -0.7388, 0.5462 | 1 | 0.853 | contrast inverted vs reference |
| AFM.npy | SE vs AFM slope |∇h| | 2.1592, -1.3377 | 1 | 0.868 |  |

## Next measurements

λ = 0.012 per minute, budget 60 min.

| Rank | Region | Uncertainty | Next | Why |
|---|---|---|---|---|
| 1 | R11 | 0.3368 | AFM frame | 34% uncertainty, mostly composition. AFM frame buys 0.36 gain for 16.7 min; next best is Point EDS spectrum (0.11 vs 0.16). |
| 2 | R10 | 0.3032 | AFM frame | 30% uncertainty, mostly BSD-vs-height ambiguity. AFM frame buys 0.41 gain for 16.7 min; next best is Point EDS spectrum (0.12 vs 0.21). |
| 3 | R9 | 0.3002 | Point EDS spectrum | 30% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is AFM frame (0.10 vs 0.11). |
| 4 | R6 | 0.2782 | Point EDS spectrum | 28% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is Zoomed BSD (0.04 vs 0.11). |
| 5 | R7 | 0.2767 | Point EDS spectrum | 28% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is Zoomed BSD (0.04 vs 0.11). |
| 6 | R14 | 0.2595 | Point EDS spectrum | 26% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is AFM frame (0.09 vs 0.13). |
| 7 | R13 | 0.2583 | Point EDS spectrum | 26% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is Zoomed BSD (0.02 vs 0.11). |
| 8 | R5 | 0.2582 | Point EDS spectrum | 26% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is Zoomed BSD (0.06 vs 0.12). |
| 9 | R15 | 0.2556 | Point EDS spectrum | 26% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is Zoomed BSD (0.04 vs 0.11). |
| 10 | R8 | 0.2499 | Point EDS spectrum | 25% uncertainty, mostly composition. Point EDS spectrum buys 0.14 gain for 0.42 min; next best is AFM frame (0.04 vs 0.13). |
| 11 | R12 | 0.249 | Point EDS spectrum | 25% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.11). |
| 12 | R3 | 0.2271 | Point EDS spectrum | 23% uncertainty, mostly composition. Point EDS spectrum buys 0.14 gain for 0.42 min; next best is Zoomed BSD (0.04 vs 0.13). |
| 13 | R2 | 0.2106 | AFM frame | 21% uncertainty, mostly BSD-vs-height ambiguity. AFM frame buys 0.33 gain for 16.7 min; next best is Point EDS spectrum (0.08 vs 0.13). |
| 14 | R16 | 0.2086 | Point EDS spectrum | 21% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is AFM frame (0.03 vs 0.12). |
| 15 | R4 | 0.0839 | Zoomed BSD | 8% uncertainty, mostly topography. Zoomed BSD buys 0.04 gain for 1 min; next best is Point EDS spectrum (0.01 vs 0.02). |
| 16 | R1 | 0.0752 | Zoomed BSD | 8% uncertainty, mostly topography. Zoomed BSD buys 0.05 gain for 1 min; next best is Point EDS spectrum (0.01 vs 0.03). |

## Accuracy against the correct answer

4 of 4 checks correct; accuracy score 0.97 (1 = exact). Source: truth.json.

| Check | Found | Correct | Error | Factor | Score | Result |
|---|---|---|---|---|---|---|
| AFM offset | 2.1592, -1.3377 | 2.18, -1.31 | 0.0346 µm | 0.9987 | 0.9261 | correct |
| EDS offset | -0.7388, 0.5462 | -0.75, 0.56 | 0.0178 µm | 0.9816 | 0.9621 | correct |
| AFM after registration vs true height | 0.999 | — | 0.3575 nm | — | 0.999 | correct |
| Heavy phase from BSD vs true phase | 0.9927 | — | —  | — | 0.9927 | correct |

## Notes

- No BSD quadrants: composition comes from BSD.npy and there is no BSD-derived height.
