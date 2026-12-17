# Video: demo with captions (2:53)

Team MOBLANDS · Roofa Hafeez · Priyanshu Bhatia · Arshitha Rajkumar · Samiya · Challenge 1.22, "Find It, Measure It"

## Files
- `docs/video/MOBLANDS_demo_captioned.mp4`: 2:53, 1920×1080, no audio, captions burned in.
- `docs/video/MOBLANDS_demo_clean.mp4`: the same video without captions.
- `docs/video/captions.srt`: the captions as a subtitle file, for an editor or to upload with the clean copy.

It shows the deck, a recording of the Streamlit dashboard on the synthetic phantoms, the model's output maps on a synthetic brass test set, accuracy charts, and the latest results (real detector effects, held-out error bars, 206 tests).

## Adding a voice
1. Play the clean MP4 and read each line below as it comes up (464 words in 2:53, about 160 words a minute). The four team members can split it: for example Roofa the opening and problem (0:00–0:37), Priyanshu the dashboard (0:37–1:52), Arshitha the results and accuracy (1:52–2:28), Samiya the latest results, roadmap and close (2:28–2:53).
2. Join voice and video in any editor (CapCut, iMovie, Clipchamp, DaVinci Resolve) or with ffmpeg:
   `ffmpeg -i MOBLANDS_demo_clean.mp4 -i voice.m4a -c:v copy -c:a aac -shortest MOBLANDS_final.mp4`
3. Or submit the captioned copy as it is: the captions carry the story.

## What is on screen and what to say

| Time | On screen | Say |
|---|---|---|
| 0:00–0:04 | Deck: cover (team names) | "Hi, we are team MOBLANDS: Roofa Hafeez, Priyanshu Bhatia, Arshitha Rajkumar and Samiya." |
| 0:04–0:09 | Deck: cover (team names) | "This is Find It, Measure It: an AI co-pilot for correlative SEM, BSD, EDS and AFM." |
| 0:09–0:13 | Deck: the problem | "A bright spot in a backscatter image has two possible causes:" |
| 0:13–0:18 | Deck: the problem | "heavier atoms, or a surface tilted toward one detector." |
| 0:18–0:22 | Deck: the problem | "Settling it takes slow EDS, AFM or FIRE scans: 15 to 25 minutes each." |
| 0:22–0:25 | Deck: the problem | "Operators guess. We want the instrument to know." |
| 0:25–0:31 | Deck: the pipeline | "Five steps: load every format onto one micrometre grid, register the instruments," |
| 0:31–0:37 | Deck: the pipeline | "separate composition from shape, plan the next measurement, and explain it in a report." |
| 0:37–0:42 | App: Correlative Layer Explorer (overlay, registration quality) | "This is the live dashboard. Every layer sits on one micrometre grid." |
| 0:42–0:47 | App: Correlative Layer Explorer (overlay, registration quality) | "Stage metadata is off by about a micrometre, so we measure the error" |
| 0:47–0:51 | App: Correlative Layer Explorer (overlay, registration quality) | "and recover injected offsets to within 0.06 µm, with a confidence for every channel." |
| 0:51–0:56 | App: BSD vs AFM Benchmark (2D maps, then 3D surfaces) | "BSD quadrants rebuild AFM height: 0.87 nm error on brass, 0.46 nm after the Z-leak fix." |
| 0:56–1:02 | App: BSD vs AFM Benchmark (2D maps, then 3D surfaces) | "Where BSD and AFM disagree, we measure why." |
| 1:02–1:07 | App: BSD vs AFM Benchmark (2D maps, then 3D surfaces) | "Each pixel is classed: agrees with AFM, Z-biased (needs EDS), or AFM needed." |
| 1:07–1:12 | App: BSD vs AFM Benchmark (2D maps, then 3D surfaces) | "In 3D, the surface rebuilt from BSD matches the AFM surface." |
| 1:12–1:16 | App: AI Measurement Planner (brass-01, then brass-02 selected) | "The planner scores every region by uncertainty removed per minute." |
| 1:16–1:21 | App: AI Measurement Planner (brass-01, then brass-02 selected) | "For brass-01 it asks for a 2-minute point EDS, not a 20-minute AFM scan," |
| 1:21–1:26 | App: AI Measurement Planner (brass-01, then brass-02 selected) | "because the disagreement there is chemical, not topographic." |
| 1:26–1:33 | App: AI Measurement Planner (brass-01, then brass-02 selected) | "For brass-02 it skips AFM too: the BSD height already covers that region, so a 20-minute scan would add little." |
| 1:33–1:40 | App: AI Measurement Planner (brass-01, then brass-02 selected) | "Each recommendation comes with a µm box, its evidence and an uncertainty breakdown." |
| 1:40–1:46 | App: Report tab (Generate report) | "One click writes the report. Every number comes from the pipeline." |
| 1:46–1:52 | App: Report tab (Generate report) | "Claude writes the explanation and cites only literature retrieved through Valency MCP." |
| 1:52–1:57 | Result images: model output maps (synthetic brass) | "Here is the model's output on a synthetic brass test set: composition, BSD height, and registered AFM and EDS." |
| 1:57–2:02 | Result images: model output maps (synthetic brass) | "The residual and per-pixel verdict show where BSD agrees with AFM, and where it needs EDS or AFM." |
| 2:02–2:09 | Accuracy charts | "Accuracy on known ground truth: stage errors recovered to 0.06 µm, BSD height within 0.46 nm of AFM." |
| 2:09–2:16 | Accuracy charts | "In a closed loop the planner ends with the lowest error: 0.793, against 0.807 for point EDS and 0.971 for AFM everywhere." |
| 2:16–2:21 | Deck: validation | "Everything is checked by one command: 55 of 55 output checks and 206 unit tests pass." |
| 2:21–2:28 | Deck: validation | "On the real Quantum Design data it caught a 12-micrometre AFM misplacement and raised BSD–AFM correlation from 0.18 to 0.69." |
| 2:28–2:33 | Deck: latest results | "Under real detector effects, EDS placement stays within 0.54 µm, down from 14–29 µm." |
| 2:33–2:38 | Deck: latest results | "And the height error bars are honest: worst-case coverage on brass rose from 55 to 71 percent." |
| 2:38–2:43 | Deck: roadmap | "Next: run the SEM digital twin live, and put AFM on every phase so the error bars hold everywhere." |
| 2:43–2:47 | Deck: roadmap | "Then run the closed loop on the real FusionScope." |
| 2:47–2:50 | Deck: close (team names) | "Find the feature. Measure it once. Know why." |
| 2:50–2:53 | Deck: close (team names) | "The code is on GitHub. Thank you from all four of us!" |

## Numbers used, and where they come from
- Stage errors to 0.06 µm, BSD height 0.87 → 0.46 nm (Z-leak fit), closed loop 0.793 vs 0.807 / 0.911 / 0.971: README, synthetic results.
- 55 of 55 output checks, 206 unit tests: `python evaluate.py --offline`, `pytest`.
- Real data, 12 µm AFM misplacement, BSD–AFM r 0.18 → 0.69: README, real-data results.
- EDS within 0.54 µm under charging and channelling (was 14–29 µm): README, real detectors item 4.
- Error-bar coverage on the worst held-out brass half 0.55 → 0.71 (68 % band), 0.76 → 0.90 (95 %): README, height uncertainty.

## Rebuilding the video
The deck slides are HTML rendered to 1920×1080 images with headless Chrome; the dashboard segment (0:09–1:52) is reused from the earlier Playwright recording of `streamlit run app.py`; the result maps come from `docs/examples/workbench_brass_shifted/maps.png`; the accuracy charts are drawn with matplotlib from the numbers above. ffmpeg joins the parts, and the captions are drawn as image overlays.
