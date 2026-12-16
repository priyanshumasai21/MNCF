# Workbench report

Created 2026-12-16T02:44:23.179Z. Grid 256 × 256 px over 60 µm (0.2344 µm/px). Composition from BSD.npy.

## Registration

| Channel | Reference | Offset (µm) | Confidence | r | Note |
|---|---|---|---|---|---|
| SE.npy | BSD.npy | 0.1377, 0.1274 | 0.513 | 0.113 | images look different: check by eye |
| BSD.npy | — | 0, 0 | — | — | reference |
| EDS_Cu.npy | BSD.npy | -0.7163, 0.5479 | 1 | 0.832 | contrast inverted vs reference |
| AFM.npy | SE | 2.2749, -1.1118 | 1 | 0.002 | contrast inverted vs reference; images look different: check by eye |

## Next measurements

λ = 0.012 per minute, budget 60 min.

| Rank | Region | Uncertainty | Next | Why |
|---|---|---|---|---|
| 1 | R11 | 0.3717 | AFM frame | 37% uncertainty, mostly composition. AFM frame buys 0.43 gain for 16.7 min; next best is Point EDS spectrum (0.11 vs 0.23). |
| 2 | R10 | 0.3199 | AFM frame | 32% uncertainty, mostly BSD-vs-height ambiguity. AFM frame buys 0.45 gain for 16.7 min; next best is Point EDS spectrum (0.12 vs 0.25). |
| 3 | R9 | 0.3105 | AFM frame | 31% uncertainty, mostly composition. AFM frame buys 0.32 gain for 16.7 min; next best is Point EDS spectrum (0.11 vs 0.12). |
| 4 | R6 | 0.2943 | Point EDS spectrum | 29% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is AFM frame (0.07 vs 0.11). |
| 5 | R7 | 0.2767 | Point EDS spectrum | 28% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is Zoomed BSD (0.04 vs 0.11). |
| 6 | R13 | 0.2761 | Point EDS spectrum | 28% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is Zoomed BSD (0.02 vs 0.11). |
| 7 | R5 | 0.2714 | Point EDS spectrum | 27% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is AFM frame (0.07 vs 0.12). |
| 8 | R14 | 0.268 | Point EDS spectrum | 27% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is AFM frame (0.11 vs 0.13). |
| 9 | R12 | 0.2679 | Point EDS spectrum | 27% uncertainty, mostly composition. Point EDS spectrum buys 0.11 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.11). |
| 10 | R15 | 0.2589 | Point EDS spectrum | 26% uncertainty, mostly composition. Point EDS spectrum buys 0.12 gain for 0.42 min; next best is Zoomed BSD (0.04 vs 0.11). |
| 11 | R8 | 0.2463 | Point EDS spectrum | 25% uncertainty, mostly composition. Point EDS spectrum buys 0.14 gain for 0.42 min; next best is AFM frame (0.04 vs 0.13). |
| 12 | R2 | 0.2223 | AFM frame | 22% uncertainty, mostly BSD-vs-height ambiguity. AFM frame buys 0.35 gain for 16.7 min; next best is Point EDS spectrum (0.08 vs 0.15). |
| 13 | R3 | 0.2192 | Point EDS spectrum | 22% uncertainty, mostly composition. Point EDS spectrum buys 0.14 gain for 0.42 min; next best is Zoomed BSD (0.04 vs 0.13). |
| 14 | R16 | 0.2 | Point EDS spectrum | 20% uncertainty, mostly composition. Point EDS spectrum buys 0.13 gain for 0.42 min; next best is Zoomed BSD (0.03 vs 0.12). |
| 15 | R4 | 0.0734 | Zoomed BSD | 7% uncertainty, mostly topography. Zoomed BSD buys 0.04 gain for 1 min; next best is Point EDS spectrum (0.01 vs 0.02). |
| 16 | R1 | 0.0727 | Zoomed BSD | 7% uncertainty, mostly topography. Zoomed BSD buys 0.05 gain for 1 min; next best is Point EDS spectrum (0.01 vs 0.03). |

## Notes

- No BSD quadrants: composition comes from BSD.npy and there is no BSD-derived height.
