# Hackathon submission checklist

ML for Microscopy Hackathon 3, December 15–17, 2026. Challenge 1.22, "Find It, Measure It".

## Submit (deadline: 17 December 2026, 11:59 PM EST)
Form: https://kaliningroup.github.io/mic_hackathon_3/submissions/ (one form per team per challenge)

Ready to paste:
| Field | Answer |
|---|---|
| Challenge | 1.22 "Find It, Measure It: AI-Guided Correlative Microscopy" (Quantum Design USA) |
| Team | MOBLANDS: Roofa Hafeez · Priyanshu Bhatia (lead) · Arshitha Rajkumar · Samiya |
| Code (a specific commit, public) | https://github.com/priyanshumasai21/MNCF/tree/claude/sweet-keller-uwv4zj (to pin a commit, open the repository's commit list and copy the newest hash into `/tree/<hash>`) |
| Summary (1–2 pages) | https://docs.google.com/document/d/1Azyqy-JiFOKLkgmciILG2iItBiA5eFNSZlptq_A06C0/edit: first set **Share → Anyone with the link → Viewer** |
| Video (~2 min) | upload the final video with voice-over (YouTube unlisted or Drive "anyone with the link"), or link the file in the repository: https://github.com/priyanshumasai21/MNCF/blob/claude/sweet-keller-uwv4zj/docs/video/MOBLANDS_demo_captioned.mp4 |

### Form fields (Tally form: https://tally.so/r/rD64k2)
| Field | Answer |
|---|---|
| Project title | Find It, Measure It: an AI co-pilot for correlative microscopy |
| Problem number | 1.22 |
| Brief description (414/500 characters) | An AI co-pilot for correlative SEM, 4-quadrant BSD, EDS and AFM. It registers all channels on one µm grid, separates composition from topography by rebuilding AFM height from BSD, and plans the next measurement by uncertainty removed per minute, using instrument times read from the metadata. On the Quantum Design data it found a 12 µm AFM misplacement (BSD–AFM r 0.18→0.69); reports cite live Valency literature. |
| Modality tags | SEM/TEM/STEM · SPM/AFM · Cross-corelative · AI agents · Digital Twin · Simulation · Valency MCP |
| Keywords | correlative microscopy, BSD, AFM, EDS, registration, active measurement planning, uncertainty |
| Code repository link | https://github.com/priyanshumasai21/MNCF (or the commit link above) |
| Video pitch link | YouTube, public or unlisted, once the voice-over is added |
| Documentation link | https://docs.google.com/document/d/1Azyqy-JiFOKLkgmciILG2iItBiA5eFNSZlptq_A06C0/edit (already "anyone with the link can view") |
| Website (if the form has a field for it, or add to the description) | https://priyanshumasai21.github.io/MNCF/ · workbench: https://priyanshumasai21.github.io/MNCF/workbench/ |
| Team size | 4 |
| M1–M4 | Priyanshu Bhatia (lead), Roofa Hafeez, Arshitha Rajkumar, Samiya · your email · affiliation (e.g. IISc Bangalore, MNCF/CeNSE) · role · site ("Online" or your local site) |
| Confirmations | tick both. The Quantum Design data package is the organizers' own and is not redistributed in the repository |

## Required deliverables
- [ ] Video, about 2 minutes (2:11): `docs/video/MOBLANDS_demo_captioned.mp4` (captions burned in) and `docs/video/MOBLANDS_demo_clean.mp4` (no captions) are up to date (16 Dec: re-recorded dashboard, roadmap slide, 0.06 µm registration, 0.46 nm BSD height, 148 tests at recording time; the repository now has 212). The website plays the captioned one. Still to do: record the voice-over from `docs/VIDEO_SCRIPT.md`; it matches the captions word for word.
- [x] Summary, 1–2 pages: "MOBLANDS – Find It, Measure It – Summary (final, 15 Dec)" in Drive, 2 pages, with real-data and live-Valency results (text also in `docs/SUMMARY.md`). Still to do: turn on link sharing, and paste the 16 Dec model-upgrade numbers from `docs/SUMMARY.md` (Registration, BSD height, Reproducibility bullets) into the Google Doc.
- [x] Code: https://github.com/priyanshumasai21/MNCF (public, with a README; checked 15 Dec)
- [x] Deck: https://claude.ai/artifact/7yGFKi93ASeewwKHTRbpNa, updated with the real-data, measured-cost and live-Valency results

## Support
Organizers are on Zoom and Slack (#main) daily from 7:30 PM to 3:30 AM IST.

## Valency MCP prize
- Valency is sponsoring a prize for the best use of Valency MCP. It is judged on how well Valency helped the project, not on how many searches were run.
- Free for academics. Sign up on Valency's site and follow its setup guide (linked from the resources page). Free Claude plans can run it.
- Help is in the hackathon Slack channel (Tom Kissane, Valency).
- Done (15 Dec): live through the Direct API (`https://mcp.valency.io/`, bearer token). `tools/valency_check.py` gets 9 sources from `list_sources`; the real-data reports cite PubMed papers per ROI; the summary names one.
- Impact write-up (18 Dec): README section "How Valency MCP Bond helped (Best Use of Valency MCP)", the website's "What Valency MCP Bond changed for us" paragraph and `docs/SUMMARY.md` say what Bond contributed: cited sources per ROI and literature checks on the methods we tried.
- Reply to Tom Kissane is drafted in Slack (your DM with him, under Drafts & Sent): review it and send it.

## Digital twins (from the hackathon's Digital Twin Systems page)
| Twin | Fit for Challenge 1.22 |
|---|---|
| Virtual SEM Simulator (INL: Aguiam, Santos): API-driven, automated scoring, hidden ground truth | **High**: SEM is our base modality, and an API lets the planner run in a closed loop on an independent simulator, not only our own phantoms |
| SPM digital twin (University of Tennessee, Knoxville; notebooks) | **High**: AFM is the reference for the BSD-vs-AFM benchmark and the planner's 20-minute action |
| TEM/STEM twins (Northwestern, dos Reis; HU Berlin, Zhao/Kumar/Koch, EDMORE) | Low: transmission imaging is outside our SEM/BSD/EDS/AFM scope |

Done: `src/closed_loop.py` runs plan → acquire → re-plan against a simulated instrument with hidden ground truth. On six brass phantoms the budget-aware planner beats point EDS on every ROI on all six (mean overall error 0.793 vs 0.807; table in the README). `src/twin_adapter.py` connects the UTK SPM twin (DTMicroscope) as the loop's AFM; run the live check with the steps in `docs/MANUAL_STEPS.md`. The INL SEM twin still needs its API from the INL team.

## Other notes
- The Miro board with this year's challenges opens December 14, 2026.
- Microscope simulators (digital twins) from the community are listed on the resources page.

## Links
- Resources: https://kaliningroup.github.io/mic_hackathon_3/resources/
- Announcement (MNCF, CeNSE, IISc): https://www.linkedin.com/posts/mncf-cense-iisc-share-7510232795105943560-xOwO

## Already prepared
- Slide deck: https://claude.ai/artifact/7yGFKi93ASeewwKHTRbpNa
- Public website: https://priyanshumasai21.github.io/MNCF/ and the upload-your-data workbench: https://priyanshumasai21.github.io/MNCF/workbench/ (published by `.github/workflows/pages.yml` once Pages is switched on)
- Test inputs for the workbench: `site/workbench/samples/*.zip`, `tools/make_test_inputs.py`, prompts in `docs/TEST_INPUT_PROMPTS.md`
- Reproducible results: `python evaluate.py --offline`
- Live demo: `streamlit run app.py`
