# Video: demo with captions (exactly 2:00)

Team MOBLANDS · Roofa Hafeez · Priyanshu Bhatia · Arshitha Rajkumar · Samiya · Challenge 1.22, "Find It, Measure It"

## Files
- `docs/video/MOBLANDS_demo_captioned.mp4`: 2:00, 1920×1080, no audio, captions burned in.
- `docs/video/MOBLANDS_demo_clean.mp4`: the same video without captions.
- `docs/video/captions.srt`: the captions as a subtitle file, for an editor or to upload with the clean copy.

It shows the deck, a recording of the Streamlit dashboard on the synthetic phantoms, the model's output maps on a synthetic brass test set, accuracy charts, and the validation results (206 tests, real data, EDS under real detector effects). Trimmed to exactly two minutes.

## Adding a voice
1. Play the clean MP4 and read each line below as it comes up (319 words in 2:00). The four team members can split it: for example Roofa the opening and problem (0:00–0:32), Priyanshu the dashboard (0:32–1:27), Arshitha the result maps and accuracy (1:27–1:47), Samiya validation and close (1:47–2:00).
2. Join voice and video in any editor (CapCut, iMovie, Clipchamp, DaVinci Resolve) or with ffmpeg:
   `ffmpeg -i MOBLANDS_demo_clean.mp4 -i voice.m4a -c:v copy -c:a aac -shortest MOBLANDS_final.mp4`
3. Or submit the captioned copy as it is: the captions carry the story.

## What is on screen and what to say

| Time | On screen | Say |
|---|---|---|
| 0:00–0:03.5 | Deck: cover (team names) | "We are team MOBLANDS: Roofa Hafeez, Priyanshu Bhatia, Arshitha Rajkumar and Samiya." |
| 0:03.5–0:07 | Deck: cover (team names) | "Find It, Measure It: an AI co-pilot for correlative SEM, BSD, EDS and AFM." |
| 0:07–0:11.5 | Deck: the problem | "A bright spot in a backscatter image has two possible causes:" |
| 0:11.5–0:16 | Deck: the problem | "heavier atoms, or a surface tilted toward one detector." |
| 0:16–0:20 | Deck: the problem | "Settling it takes slow EDS, AFM or FIRE scans: 15 to 25 minutes each." |
| 0:20–0:26 | Deck: the pipeline | "Five steps: load every format onto one micrometre grid, register the instruments," |
| 0:26–0:32 | Deck: the pipeline | "separate composition from shape, plan the next measurement, and explain it in a report." |
| 0:32–0:37 | App: Correlative Layer Explorer | "This is the live dashboard. Every layer sits on one micrometre grid." |
| 0:37–0:42 | App: Correlative Layer Explorer | "Stage metadata is off by about a micrometre, so we measure the error" |
| 0:42–0:46 | App: Correlative Layer Explorer | "and recover injected offsets to within 0.06 µm, with a confidence for every channel." |
| 0:46–0:51 | App: BSD vs AFM Benchmark (2D, then 3D) | "BSD quadrants rebuild AFM height: 0.87 nm error on brass, 0.46 nm after the Z-leak fix." |
| 0:51–0:57 | App: BSD vs AFM Benchmark (2D, then 3D) | "Where BSD and AFM disagree, we measure why." |
| 0:57–1:02 | App: BSD vs AFM Benchmark (2D, then 3D) | "Each pixel is classed: agrees with AFM, Z-biased (needs EDS), or AFM needed." |
| 1:02–1:07 | App: BSD vs AFM Benchmark (2D, then 3D) | "In 3D, the surface rebuilt from BSD matches the AFM surface." |
| 1:07–1:11 | App: AI Measurement Planner | "The planner scores every region by uncertainty removed per minute." |
| 1:11–1:16 | App: AI Measurement Planner | "For brass-01 it asks for a 2-minute point EDS, not a 20-minute AFM scan," |
| 1:16–1:21 | App: AI Measurement Planner | "because the disagreement there is chemical, not topographic." |
| 1:21–1:27 | App: Report tab | "One click writes the report: Claude explains, and every number comes from the pipeline." |
| 1:27–1:31 | Result images: model output maps (synthetic brass) | "The model's output on a synthetic brass test: composition, BSD height, registered AFM and EDS." |
| 1:31–1:35 | Result images: model output maps (synthetic brass) | "The verdict map shows where BSD agrees with AFM, and where it needs EDS or AFM." |
| 1:35–1:41 | Accuracy charts | "Stage errors recovered to 0.06 µm, and BSD height within 0.46 nm of AFM." |
| 1:41–1:47 | Accuracy charts | "The planner ends with the lowest error, 0.793, and the error bars hold on held-out data." |
| 1:47–1:51.5 | Deck: validation | "On the real Quantum Design data it caught a 12-micrometre AFM misplacement." |
| 1:51.5–1:56 | Deck: validation | "206 tests and 55 of 55 checks pass; EDS stays within 0.54 µm under real detector effects." |
| 1:56–2:00 | Deck: close (team names) | "Find the feature. Measure it once. Know why. Thank you!" |

## Numbers used, and where they come from
- Stage errors to 0.06 µm, BSD height 0.87 → 0.46 nm (Z-leak fit), closed loop 0.793 vs 0.807 / 0.911 / 0.971: README, synthetic results.
- 55 of 55 output checks, 206 unit tests: `python evaluate.py --offline`, `pytest`.
- Real data, 12 µm AFM misplacement, BSD–AFM r 0.18 → 0.69: README, real-data results.
- EDS within 0.54 µm under charging and channelling (was 14–29 µm): README, real detectors item 4.
- Error-bar coverage on the worst held-out brass half 0.55 → 0.71 (68 % band), 0.76 → 0.90 (95 %): README, height uncertainty.

## Rebuilding the video
The deck slides are HTML rendered to 1920×1080 images with headless Chrome; the dashboard segment (0:20–1:27, three cuts) is reused from the earlier Playwright recording of `streamlit run app.py`; the result maps come from `docs/examples/workbench_brass_shifted/maps.png`; the accuracy charts are drawn with matplotlib from the numbers above. ffmpeg joins the parts, and the captions are drawn as image overlays.
