# Steps you have to do by hand

These steps need your accounts or your own computer, so they can't be done from
the cloud session. Each one ends with a check that says it worked.

Before you start, on your own computer (Windows, macOS or Linux, Python 3.10+):

```
git clone https://github.com/priyanshumasai21/MNCF.git
cd MNCF
python -m venv .venv
# macOS/Linux:  source .venv/bin/activate
# Windows:      .venv\Scripts\activate
pip install -r requirements.txt
python -m pytest -q          # should end with "passed"
```

---

## 0. What the hackathon Slack says (checked 15 Dec 2026)

- **Valency** is meant to be added as a connector in Claude or ChatGPT ("free in both
  stores"); setup guide at docs.valency.io. Help: #valency-mcp, Tom Kissane
  (tom@valency.io). For calling it from our Python code we need the MCP URL and a
  token: a draft DM to Tom asking for exactly that is in your Slack Drafts.
- **Anthropic award ("best agent-driven instrument project")**: an organiser (Boris)
  confirmed in #main that agents controlling a digital twin such as DTMicroscope
  count, and that one submission can be considered for several awards.
- **Submissions**: one project per team per challenge. A team working on several
  challenges submits each separately.
- **Challenge 1.22 data**: no download link has been posted in #challenge-1-22 yet. A
  draft DM to Boris asking for it is in your Slack Drafts.
- **SEM twin alternative**: the HU Berlin EDMORE app (posted in #main, help in
  #edmore-playground-app) includes a calibrated SEM twin with a Zeiss SmartSEM-style
  API, HTTP and MCP interfaces. It is a candidate for our SEM/BSD adapter while the
  INL simulator has no public API.

## 1. Valency (literature for the co-pilot): DONE, live

Status (15 Dec 2026): working. The MNCF environment's network secret for
`mcp.valency.io` now carries the token with the `Bearer` prefix.
`tools/valency_check.py` gets 9 sources from `list_sources` and 3 PubMed references
from `semantic_search_papers`, and the real-data reports cite live papers. **Revoke
the token that was pasted in chat** (Valency Hub → Settings → Access tokens), create a
new one, and save it in the MNCF environment's network secrets (header
`Authorization`, prefix `Bearer`). The `hub.valency.io/connect?client=claude` link is
only for the Claude app connector; the pipeline doesn't need it.

The original setup notes follow.

Our code talks to Valency **directly as an MCP server** (Valency calls this the
"Direct API"). You do **not** need to add Valency as a Claude connector; connectors
sign in with OAuth, the Direct API uses a token.

1. Sign in at https://hub.valency.io and open **Settings → Access tokens**
   (https://hub.valency.io/settings/access-tokens). Create a token and copy it.
2. The server address is fixed: `https://mcp.valency.io/` (from
   https://docs.valency.io/guides/api/). The token goes in the header
   `Authorization: Bearer <token>`.
3. Set them in the terminal (never put them in a file you commit):

   macOS/Linux:
   ```
   export VALENCY_MCP_URL="https://mcp.valency.io/"
   export VALENCY_API_KEY="<your-token>"
   ```
   Windows PowerShell:
   ```
   $env:VALENCY_MCP_URL="https://mcp.valency.io/"
   $env:VALENCY_API_KEY="<your-token>"
   ```
   If Valency gave you a command instead of a URL:
   `export VALENCY_MCP_COMMAND="<the command>"` (PowerShell: `$env:VALENCY_MCP_COMMAND="..."`).
4. Check the connection:
   ```
   python tools/valency_check.py
   ```
   **Worked if:** it prints the server's tools, then a few references, and ends
   without an error. If it fails, the last line says why (wrong URL, bad key,
   no network).
5. For Claude to write the report text, also sign in to the Claude API:
   `ant auth login` (or set `ANTHROPIC_API_KEY`). Without it the report is still
   written, by the offline template.
6. Run the full evaluation online:
   ```
   python evaluate.py
   ```
   **Worked if:** each `reports/<sample>_metrics.json` says the references came from
   Valency, and `reports/<sample>_report.md` cites them.
7. For the Valency prize (judged on how much Valency helped, not on search count):
   take a screenshot of `valency_check.py` and of one report section with Valency
   citations, and note in the summary which ROI decision a reference changed.

In this cloud session the token is saved as a network secret for
`mcp.valency.io` on the **MNCF** environment (the proxy adds it to each request).
On 15 Dec the server answered "Authorization header must use the Bearer scheme",
so the saved secret is not being sent as `Bearer <token>`. Fix: cloud environment
menu (session title bar) → **MNCF** → Edit → Network secrets → the Valency entry:
header `Authorization`, prefix **Bearer**, value = the token only (without the word
"Bearer"). Then tell me and I'll run the check and the online evaluation.

---

## 2. SPM digital twin (University of Tennessee, DTMicroscope): DONE, run live

Status (16 Dec 2026): run against the live twin server on macOS (DTMicroscope 0.0.1;
it also needs `pip install numba`). The adapter check printed the 5 × 5 µm field and
`OK: the closed loop can use this twin as its AFM.`, and `python -m src.twin_loop
--data-path dset_spm1.h5` scored a whole closed loop against the twin's surface (15
live AFM scans with the feedback-lag artefact; results in the README). The steps
below repeat it on your computer.

The adapter is ready: `src/twin_adapter.py` makes the twin act as our AFM.
You run the twin's server; our code connects to it.

1. Install the twin (in the same environment, or a separate one):
   ```
   pip install pyro5 scifireaders sidpy pynsid numba
   pip install git+https://github.com/pycroscopy/DTMicroscope.git
   ```
2. Download its example AFM dataset into the folder where you will start the server:
   ```
   curl -L -o dset_spm1.h5 https://github.com/pycroscopy/DTMicroscope/raw/boris_dev/DTMicroscope/test/datasets/dset_spm1.h5
   ```
3. **Terminal 1:** start the twin's server and leave it running:
   ```
   run_server_afm
   ```
   It prints `Server is ready. Object uri = PYRO:microscope.server@...:9092`.
4. **Terminal 2** (in the MNCF folder, environment activated):
   ```
   python -m src.twin_adapter --pyro PYRO:microscope.server@localhost:9092 \
       --data-path dset_spm1.h5 --data-source Compound_Dataset_1
   ```
   (On Windows write it on one line without the `\`.)
   **Worked if:** it prints the twin's scan field in µm, a height range in nm, and
   `OK: the closed loop can use this twin as its AFM.`
5. Easier option: the twin's own Colab notebook does steps 1–3 for you:
   https://github.com/pycroscopy/DTMicroscope/blob/main/notebooks/AFM/0_AFM_Basic_functionality_COLAB_Hackaton.ipynb
   Run its first cells, then run step 4 in a Colab cell
   (`!git clone https://github.com/priyanshumasai21/MNCF.git` first).
6. Take a screenshot of step 4's output for the video and summary.

7. Score a whole loop against the twin's surface (server still running):
   ```
   python -m src.twin_loop --data-path dset_spm1.h5
   ```
   **Worked if:** it prints the twin field (5.0 µm), the artefact's RMSE, a policy
   table and `live twin AFM scans during the loop: 15`. It writes
   `reports/closed_loop_twin.{json,png}`.

What this proves: our planner's "AFM" action can be served by an independent
digital twin with real-instrument artefacts (tip shape, PID lag), and the whole loop
can be scored against the twin's own surface rather than our phantom.

---

## 3. SEM twin (EDMORE, Berlin site): adapter done, you run the app

`src.twin_adapter.EdmoreSEM` drives the EDMORE GeminiSEM 500 twin through its
SmartSEM-style EM API (port 8300). For a `zoom_bsd` action it moves the stage to the
box, sets the magnification, grabs an InLens SE frame and an ESB (material-contrast)
frame, and resamples both onto the box. Tested against a fake EM API; not yet
against the real app, because the app runs on your computer.

The twin has no 4-quadrant BSD and no EDS, so it supplies `SE` and
`BSD_composition` only. AFM stays on DTMicroscope (section 2), and EDS stays
simulated. It also has none of the challenge samples (it has tin balls,
gold-on-carbon, a calibration grid and paper), so it tests the loop's control
path, not the brass/polymer/wire science.

1. Install: macOS/Windows from
   https://github.com/ben-mengz/EDMORE/releases/tag/v0.4.1 (unsigned: see its
   Getting started page), Linux with the one-line `run-linux.sh` command in its README.
2. Open the app and wait until the SEM card on **Overview** is green.
3. Control panel → **Twins & ports** → **Your own Python scripts** → **Copy**. This
   is the app's Python, which has `sem_twin.client`.
4. From the MNCF folder, with that Python:
   `"<app python>" -m src.twin_adapter --edmore 127.0.0.1:8300`
   It prints the stage position and the measured stage-to-image axis signs, then
   grabs one SE + ESB zoom. Send me the output.
5. In a closed loop: `RoutedInstrument(PhantomInstrument(...), {"zoom_bsd":
   EdmoreSEM.from_host(), "afm": DTMicroscopeAFM.from_pyro(...)})`.

The INL Virtual SEM Simulator still has no public API; ask on Slack if you want it too.

---

## 4. Real Quantum Design data

The challenge's real exports are not in this repository.

1. Download the Challenge 1.22 data from the hackathon (Miro board or Slack).
2. Put each sample in its own folder under `data/real/` (for example
   `data/real/brass`, `data/real/PS_LDPE`, `data/real/Nb3Sn`), then run:
   ```
   python inspect_dataset.py data/real --stats -v
   python evaluate.py --data data/real --offline
   ```
3. If `inspect_dataset` reports unrecognised files or missing pixel sizes, push the
   data (or a small sample of it) to a branch, or share a Drive folder, and tell me:
   I'll adjust the loader patterns and planner costs.

---

## 5. Submission (needs you)

Everything else is ready; `docs/SUBMISSION.md` has the form answers to paste.
- [ ] Switch on the public website (one click, needs repository admin): GitHub → MNCF →
      Settings → Pages → Build and deployment → Source: **GitHub Actions**. Then Actions →
      "Publish website" → Run workflow (or push any change under `site/`). The site appears at
      https://priyanshumasai21.github.io/MNCF/ and the workbench at https://priyanshumasai21.github.io/MNCF/workbench/.
- [ ] Put the website on the repository page: GitHub → MNCF → the gear next to **About** →
      Website: https://priyanshumasai21.github.io/MNCF/ → Save (this session may not change
      repository settings).
- [ ] Record the voice-over for the ~2-minute video (script `docs/VIDEO_SCRIPT.md`, which
      matches the burned-in captions).
- [ ] Turn on link sharing for the summary doc "MOBLANDS – Find It, Measure It – Summary
      (final, 15 Dec)": Share → Anyone with the link → Viewer.
- [ ] Send the drafted reply to Tom Kissane (Slack, Drafts & Sent).
- [ ] Revoke the Valency token that was pasted in chat; save a new one in the MNCF
      environment's network secrets (header `Authorization`, prefix `Bearer`).
- [ ] Submit at https://kaliningroup.github.io/mic_hackathon_3/submissions/ before
      17 Dec 2026, 11:59 PM EST, with a link to a specific commit.
