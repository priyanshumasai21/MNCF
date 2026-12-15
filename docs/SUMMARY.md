# Find It, Measure It: an AI co-pilot for correlative microscopy
**Team MOBLANDS** · Priyanshu Bhatia · ML for Microscopy Hackathon 3, Challenge 1.22 (Quantum Design USA) · Code: [github.com/priyanshumasai21/MNCF](https://github.com/priyanshumasai21/MNCF) · Website: [priyanshumasai21.github.io/MNCF](https://priyanshumasai21.github.io/MNCF/) · Try it on your own data: [Workbench](https://priyanshumasai21.github.io/MNCF/workbench/)

## Summary
We built an open, reproducible pipeline that puts SEM, 4-quadrant BSD, EDS and AFM data on one micrometre grid, decides whether bright BSD contrast comes from composition or surface shape, and recommends the next measurement that removes the most uncertainty per minute of instrument time. On synthetic phantoms with known ground truth, it recovers stage errors to within 0.09 µm, rebuilds AFM height from BSD to 0.87 nm, and in a closed loop beats every fixed policy we tested. On the real Quantum Design data it finds a 12 µm AFM misplacement in the saved coordinates and raises the brass BSD-vs-AFM correlation from 0.18 to 0.69.

## Problem
A bright BSD spot means heavier atoms (composition) or a surface tilted toward one detector (shape). Telling them apart needs slow measurements: an EDS map takes about 15 minutes, AFM about 20, a FIRE mechanical map about 25. The challenge samples make this hard: Cu-Zn brass (Cu and Zn differ by one in Z), a PS/LDPE blend where EDS and BSD barely separate the phases, and an Nb₃Sn wire imaged at 700, 60 and 20 µm, where small fields must be placed inside large ones.

## Method
1. **Load.** One data model for common image, spectrum and HDF5 formats and the FusionScope package, with physical units, µm positions and the field hierarchy.
2. **Register.** Phase correlation over intensity and gradient pairings gives the coarse shift; a masked cross-correlation wide search finds offsets far beyond the nominal overlap, accepted only when several pairings agree; mutual information refines an affine transform, kept only if it helps; a thin-plate spline corrects AFM drift. Each AFM placement is repeated against BSD height: agreement raises confidence, disagreement marks it contested.
3. **Separate composition from shape.** The quadrant sum gives composition and quadrant differences give surface slopes. We test all eight quadrant labellings, calibrate the gain on half of the AFM field and score on the other half, and integrate the slopes (Frankot-Chellappa, Poisson). Where BSD height disagrees with AFM, a joint fit measures the Z-bias, and each pixel is classed as agree, Z-biased or AFM needed.
4. **Plan.** Seven feature maps propose regions of interest (ROIs). Each ROI gets an uncertainty budget, and the planner weighs each action's information gain against its time: zoomed BSD, point EDS, EDS map, AFM and FIRE. Times are read from the instrument metadata where recorded (line rate × lines, EDS real time), otherwise estimated. Two terms come from the data: a calibrated BSD height lowers the need for AFM, and EDS is weighted by how strongly it tracks the BSD composition contrast. Output is JSON with a µm box, evidence, uncertainty breakdown and justification.
5. **Explain.** Claude writes the report's interpretation; every number comes from the pipeline, and it may cite only references retrieved per ROI through the Valency MCP Direct API (live: PubMed/arXiv papers, e.g. Neggers et al., Ultramicroscopy 2021, on multi-detector BSE topography). Offline, a deterministic report is written instead.

## Results (synthetic phantoms with known ground truth)
- **Registration:** stage errors recovered to 0.026 µm (brass AFM), 0.089 µm (brass EDS, 0.625 µm pixels), 0.033 µm (PS/LDPE AFM) and 0.035 µm (Nb₃Sn nested AFM).
- **BSD height vs AFM:** brass RMSE 0.87 nm on 3.95 nm relief (r = 0.976); PS/LDPE 2.45 nm on 13.0 nm (r = 0.982).
- **Planner:** on brass every top ROI gets a 2-minute point EDS, because zinc at the feature is the main unknown and EDS tracks the BSD contrast (|r| = 0.84); AFM is skipped where BSD height already covers the region. On PS/LDPE (|r| = 0.02) it picks zoomed BSD instead.
- **Closed loop:** plan → measure → re-plan against a simulated instrument, scored against hidden ground truth (error, start = 1). On six brass phantoms over 90 minutes, the budget-aware planner scores 0.793, against 0.807 for point EDS on every ROI, 0.911 for random actions and 0.971 for AFM on every ROI. It wins on all six, by small margins (0.005–0.026).
- **Reproducibility:** `python evaluate.py --offline` passes 55 of 55 checks in 2–6 s per sample and records input hashes and package versions; 137 unit tests pass. A Streamlit dashboard (`streamlit run app.py`) shows every step.

## Results on the real Quantum Design data
All three samples pass their 14 output checks (`python evaluate.py --data data/real`).
- **Registration:** the saved stage coordinates are not pixel-accurate. Brass AFM sits (+10.4, −6.2) µm from its saved position; at our placement AFM correlates with the saved BSD height at r = 0.86, against −0.34 at the saved coordinates and 0.22 at the package's landmark anchor. A second registration against BSD height agrees within 0.13 µm (confidence 0.91). Polymer fine-area AFM: the two references agree within 0.28 µm (confidence 0.17 → 0.54); broad-area AFM: they differ by 0.73 µm, and the two FIRE maps from the same scan settle it 2–0 for our placement.
- **BSD height vs AFM:** brass r = 0.69, RMSE 25 nm on 34 nm relief; PS/LDPE r = 0.51 (broad) and 0.26 (fine, 13 nm relief).
- **Real timings change the plan:** a full 90×90 EDS map took 67.5 min, a point spectrum 25 s and an AFM frame 8–33 min. With these times, 10 of 24 recommendations change: on brass, 7 ROIs switch from an EDS map to a point spectrum, and on PS/LDPE, 3 switch from FIRE to AFM.

## Limitations and next steps
- Phantoms lack charging, channelling and detector non-uniformity; on real polymer data BSD height is weak because the relief is only 13 nm.
- SEM zoom times are not recorded in the package, so they stay estimates; the broad-area polymer AFM is placed by majority vote (confidence 0.4), not by agreement.
- Adapters for the UTK SPM and EDMORE SEM digital twins are written and tested on stand-ins; running the full loop on live twins is next.
