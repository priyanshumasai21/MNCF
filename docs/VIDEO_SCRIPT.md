# Video: 2-minute demo with captions

Team MOBLANDS · Priyanshu Bhatia · Challenge 1.22, "Find It, Measure It"

## Files
- `docs/video/MOBLANDS_demo_captioned.mp4`: 2:11, 1920×1080, no audio, captions burned in. It shows the deck slides and a real recording of the Streamlit dashboard running on the synthetic phantoms.
- `docs/video/MOBLANDS_demo_clean.mp4`: the same video with no captions.
- `docs/video/captions.srt`: the same captions as a subtitle file, for an editor or for uploading with an uncaptioned copy.

## How to finish it
1. Play the MP4 and read each caption aloud as it appears, while recording your voice. The captions are timed for a calm pace: about 290 words in 2 minutes.
2. Add the voice track in any editor: CapCut, iMovie, Clipchamp, DaVinci Resolve, or with ffmpeg:
   `ffmpeg -i MOBLANDS_demo_captioned.mp4 -i voice.m4a -c:v copy -c:a aac -shortest MOBLANDS_final.mp4`
3. Or skip the voice and submit it as is, since the captions carry the story.

## What is on screen and what to say

| Time | On screen | Say |
|---|---|---|
| 0:00–0:04 | Deck: cover | "Hi, I'm Priyanshu Bhatia from team MOBLANDS." |
| 0:04–0:09 | Deck: cover | "This is Find It, Measure It: an AI co-pilot for correlative SEM, BSD, EDS and AFM." |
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
| 1:52–1:58 | Deck: validation | "On the real Quantum Design data it caught a 12-micrometre AFM misplacement. 143 tests pass." |
| 1:58–2:01 | Deck: roadmap | "Next: run the full loop on a live SPM twin and add the INL Virtual SEM." |
| 2:01–2:05 | Deck: roadmap | "Then learn action values on more than one phantom family." |
| 2:05–2:08 | Deck: close | "Find the feature. Measure it once. Know why." |
| 2:08–2:11 | Deck: close | "The code is on GitHub. Thank you!" |

## Rebuilding the video
The visuals were made by rendering the deck slides to images, recording the dashboard with Playwright (`streamlit run app.py`, synthetic demo data, brass sample), and joining them with ffmpeg. Rerun the same steps after any change to the app or the numbers.
