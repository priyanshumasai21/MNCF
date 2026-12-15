# Find It, Measure It: an AI co-pilot for correlative microscopy
**Team MOBLANDS** · Priyanshu Bhatia · ML for Microscopy Hackathon 3, Challenge 1.22 (Quantum Design USA) · Code: [github.com/priyanshumasai21/MNCF](https://github.com/priyanshumasai21/MNCF)

## Summary
We built an open, reproducible pipeline that puts SEM, 4-quadrant BSD, EDS and AFM data on one micrometre grid, decides whether bright BSD contrast comes from composition or surface shape, and recommends the next measurement that removes the most uncertainty per minute of instrument time. On synthetic phantoms with known ground truth, it recovers stage errors to within 0.09 µm, rebuilds AFM height from BSD to 0.87 nm, and in a closed loop chooses measurements that beat every fixed policy we tested.

## Problem
A bright BSD spot means heavier atoms (composition) or a surface tilted toward one detector (shape). Telling them apart needs slow measurements: an EDS map takes about 15 minutes, AFM about 20, a FIRE mechanical map about 25. Operators choose by intuition, and a wrong guess wastes instrument time. The challenge samples make this hard: Cu-Zn brass (Cu and Zn differ by one in Z), a PS/LDPE blend where EDS and BSD barely separate the phases, and an Nb₃Sn wire imaged at 700, 60 and 20 µm, where small fields must be placed inside large ones.

## Method
1. **Load.** One data model for TIFF, PNG, NPY/NPZ, CSV, Gwyddion text, EMSA, RPL/RAW and HDF5, with physical units, µm positions and the field hierarchy. Every loader assumption is recorded.
2. **Register.** Phase correlation over intensity and gradient pairings, scored by peak-to-sidelobe ratio, gives the coarse shift; mutual information refines an affine transform, kept only if it helps; a thin-plate spline corrects AFM drift. Implausible jumps are rejected, and every channel gets a 0–1 confidence.
3. **Separate composition from shape.** The quadrant sum gives composition and quadrant differences give surface slopes. We test all eight quadrant labellings, calibrate the gain on half of the AFM field and score on the other half, and integrate the slopes (Frankot-Chellappa, Poisson). Where BSD height disagrees with AFM, a joint fit measures the Z-bias, and each pixel is classed as agree, Z-biased or AFM needed.
4. **Plan.** Seven feature maps propose regions of interest (ROIs). Each ROI gets an uncertainty budget, and the planner weighs each action's information gain against its time: zoomed BSD (1 min), point EDS (2), EDS map (15), AFM (20) and FIRE (25). Two terms come from the data: a calibrated BSD height lowers the need for AFM, and EDS is weighted by how strongly it tracks the BSD composition contrast. Output is JSON with a µm box, evidence, uncertainty breakdown and justification.
5. **Explain.** Claude writes the report's interpretation; every number comes from the pipeline, and it may cite only references retrieved per ROI through Valency MCP. Offline, a deterministic report is written instead.

## Results (synthetic phantoms with known ground truth)
- **Registration:** stage errors recovered to 0.026 µm (brass AFM), 0.089 µm (brass EDS, 0.625 µm pixels), 0.033 µm (PS/LDPE AFM) and 0.035 µm (Nb₃Sn nested AFM).
- **BSD height vs AFM:** brass RMSE 0.87 nm on 3.95 nm relief (r = 0.976); PS/LDPE 2.45 nm on 13.0 nm (r = 0.982). On brass, 67–76 % of pixels agree with AFM, 8–20 % are Z-biased and 13–16 % need AFM.
- **Planner:** on brass every top ROI gets a 2-minute point EDS, because zinc at the feature is the main unknown and EDS tracks the BSD contrast (|r| = 0.84); AFM is skipped where BSD height already covers the region. On PS/LDPE (|r| = 0.02) it picks zoomed BSD instead.
- **Closed loop:** plan → measure → re-plan against a simulated instrument, scored against hidden ground truth (error, start = 1). On six brass phantoms over 90 minutes, the budget-aware planner scores 0.793, against 0.807 for point EDS on every ROI, 0.911 for random actions and 0.971 for AFM on every ROI. It beats point EDS on all six, two never used in development; the margins are small (0.005–0.026).
- **Reproducibility:** `python evaluate.py --offline` passes 55 of 55 checks in 2–6 s per sample and records input hashes and package versions; 112 unit tests pass. A Streamlit dashboard (`streamlit run app.py`) shows the layers, benchmark, planner and report.

## Limitations and next steps
- All results are on synthetic phantoms without charging, channelling or detector non-uniformity; next is running evaluate.py on the Quantum Design exports.
- Action costs and weights are hand-set priors with data-driven corrections; next is learning them from closed-loop runs and operators' timings.
- A field crossing only a smooth band cannot be placed along the band; such fields should be flagged.
- Claude and Valency MCP were tested against mocks; the live connection is next.
