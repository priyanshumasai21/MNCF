# Hackathon submission checklist

ML for Microscopy Hackathon 3, December 15–17, 2026. Challenge 1.22, "Find It, Measure It".

## Required deliverables
- [ ] Video, about 2 minutes: captioned visuals are ready in `docs/video/MOBLANDS_demo_captioned.mp4`, with the script in `docs/VIDEO_SCRIPT.md`. Still to do: record the voice-over, or submit with captions only.
- [x] Summary, 1–2 pages (Google Docs preferred): a 2-page Google Doc in the team Drive. The updated, shortened text is in `docs/SUMMARY.md`; paste it into the Google Doc.
- [x] Code: https://github.com/priyanshumasai21/MNCF (make sure the judges can access it)

## Support
Organizers are on Zoom and Slack daily from 7:30 PM to 3:30 AM IST. The Slack link is still to be shared.

## Valency MCP prize
- Valency is sponsoring a prize for the best use of Valency MCP. It is judged on how well Valency helped the project, not on how many searches were run.
- Free for academics. Sign up on Valency's site and follow its setup guide (linked from the resources page). Free Claude plans can run it.
- Help is in the hackathon Slack channel (Tom Kissane, Valency).
- Our position: `src/agent_copilot.py` already has `ValencyMCPProvider` (set `VALENCY_MCP_URL` or `VALENCY_MCP_COMMAND`, plus `VALENCY_API_KEY`), but it has only been tested against mocks.
- Ready: `python tools/valency_check.py` tests the connection in one step (checked against a local stand-in MCP server).
- To do: connect a real account, run the co-pilot live, and show real citations in the video and summary.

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
- Reproducible results: `python evaluate.py --offline`
- Live demo: `streamlit run app.py`
