# Workbench report

Created 2026-12-16T12:44:12.808Z. Grid 256 × 256 px over 60 µm (0.2344 µm/px). Composition from BSD.npy.

## Registration

| Channel | Reference | Offset (µm) | Confidence | r | Note |
|---|---|---|---|---|---|
| SE.npy | BSD.npy | 0.1392, 0.1245 | 0.513 | 0.113 | images look different: check by eye |
| BSD.npy | — | 0, 0 | — | — | reference |
| EDS_Cu.npy | BSD.npy | -0.7425, 0.5453 | 1 | 0.856 | contrast inverted vs reference |
| AFM.npy | SE | 2.2778, -1.1133 | 1 | 0.002 | contrast inverted vs reference; images look different: check by eye |

## Next measurements

λ = 0.012 per minute, budget 60 min.

| Rank | Region | Uncertainty | Next | Why |
|---|---|---|---|---|
| 1 | R11 | 0.3712 | AFM frame | 37% uncertainty, mostly composition. AFM frame buys 0.43 gain for 16.7 min; next best is Point EDS spectrum (0.11 vs 0.23). |
| 2 | R10 | 0.3196 | AFM frame | 32% uncertainty, mostly BSD-vs-height ambiguity. AFM frame buys 0.44 gain for 16.7 min; next best is Point EDS spectrum (0.12 vs 0.24). |
| 3 | R9 | 0.3102 | AFM frame | 31% uncertainty, mostly composition. AFM frame buys 0.32 gain for 16.7 min; next best is Point EDS spectrum (0.11 vs 0.12). |
| 4 | R6 | 0.2941 | Point EDS spectrum | 29% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is AFM frame (0.07 vs 0.11). |
| 5 | R7 | 0.2768 | Point EDS spectrum | 28% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is Zoomed BSD (0.04 vs 0.11). |
| 6 | R13 | 0.2763 | Point EDS spectrum | 28% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is Zoomed BSD (0.02 vs 0.11). |
| 7 | R5 | 0.271 | Point EDS spectrum | 27% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is AFM frame (0.06 vs 0.12). |
| 8 | R12 | 0.268 | Point EDS spectrum | 27% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.11). |
| 9 | R14 | 0.2679 | Point EDS spectrum | 27% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is AFM frame (0.10 vs 0.13). |
| 10 | R15 | 0.2587 | Point EDS spectrum | 26% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is Zoomed BSD (0.04 vs 0.11). |
| 11 | R8 | 0.2464 | Point EDS spectrum | 25% uncertainty, mostly composition. Point EDS spectrum buys 0.14 gain for 0.42 min; next best is AFM frame (0.04 vs 0.13). |
| 12 | R2 | 0.2223 | AFM frame | 22% uncertainty, mostly BSD-vs-height ambiguity. AFM frame buys 0.35 gain for 16.7 min; next best is Point EDS spectrum (0.08 vs 0.15). |
| 13 | R3 | 0.219 | Point EDS spectrum | 22% uncertainty, mostly composition. Point EDS spectrum buys 0.14 gain for 0.42 min; next best is Zoomed BSD (0.04 vs 0.13). |
| 14 | R16 | 0.1998 | Point EDS spectrum | 20% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.12). |
| 15 | R4 | 0.0733 | Zoomed BSD | 7% uncertainty, mostly topography. Zoomed BSD buys 0.04 gain for 1 min; next best is Point EDS spectrum (0.01 vs 0.02). |
| 16 | R1 | 0.0728 | Zoomed BSD | 7% uncertainty, mostly topography. Zoomed BSD buys 0.05 gain for 1 min; next best is Point EDS spectrum (0.01 vs 0.03). |

## Accuracy against the correct answer

4 of 4 checks correct; accuracy score 0.8711 (1 = exact). Source: truth.json.

| Check | Found | Correct | Error | Factor | Score | Result |
|---|---|---|---|---|---|---|
| AFM offset | 2.2778, -1.1133 | 2.18, -1.31 | 0.2197 µm | 0.9969 | 0.5313 | correct |
| EDS offset | -0.7425, 0.5453 | -0.75, 0.56 | 0.0165 µm | 0.9843 | 0.9648 | correct |
| AFM after registration vs true height | 0.9955 | — | 0.7409 nm | — | 0.9955 | correct |
| Heavy phase from BSD vs true phase | 0.9927 | — | —  | — | 0.9927 | correct |

## Notes

- No BSD quadrants: composition comes from BSD.npy and there is no BSD-derived height.
