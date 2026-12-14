# Video script (about 2 minutes)

Team MOBLANDS · Priyanshu Bhatia · Challenge 1.22, "Find It, Measure It"

About 290 spoken words, which comes to roughly 2 minutes at a calm pace. Record a screen capture of the slide deck and the dashboard (`streamlit run app.py`) with your voice over it.

| Time | On screen | Say |
|---|---|---|
| 0:00–0:12 | Deck slide 1 (cover) | "Hi, I'm Priyanshu Bhatia from team MOBLANDS. This is Find It, Measure It: an AI co-pilot for correlative SEM, BSD, EDS and AFM microscopy." |
| 0:12–0:30 | Slide 2 (problem) | "A bright spot in a backscatter image has two possible causes: heavier atoms, or a surface tilted toward one detector. Settling it takes slow measurements, EDS maps, AFM or FIRE, at 15 to 25 minutes each. Operators guess. We want the instrument to know." |
| 0:30–0:45 | Slide 4 (pipeline) | "Our pipeline has five steps: load every format onto one micrometre grid, register the instruments, separate composition from shape, plan the next measurement, and explain it in a report." |
| 0:45–1:00 | Slide 5 (registration) | "Stage metadata is off by about a micrometre. Phase correlation, mutual information and a drift map recover injected errors to within 0.09 micrometres, with a confidence for every channel." |
| 1:00–1:20 | Slides 6–7 (BSD and Z-bias) | "The four BSD quadrants rebuild the AFM height to 0.87 nanometres on brass. Where they disagree, we measure why: each pixel is classed as agreeing, Z-biased, which calls for EDS, or AFM needed." |
| 1:20–1:45 | Dashboard, Planner tab: click the top ROI | "The planner scores every region by uncertainty removed per minute. Here it asks for a two-minute point EDS, not a twenty-minute AFM scan, because the disagreement is chemical. Claude writes the explanation and cites only literature retrieved through Valency MCP." |
| 1:45–2:00 | Slide 12 (validation), then slide 14 | "One command checks everything: 104 tests and 55 of 55 output checks, in seconds. Find the feature, measure it once, know why. The code is on GitHub. Thank you." |

## Recording tips
- Start the dashboard before recording; the first run takes a few seconds.
- Use the deck's Present mode so the slides fill the screen.
- Mention on screen or aloud that the results come from synthetic phantoms with known ground truth.
- If Valency is connected live before you record, show one real citation in the Report tab.
