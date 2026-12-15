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

## 1. Valency (literature for the co-pilot)

Our code talks to Valency **directly as an MCP server**. You do **not** need to add
Valency as a Claude connector. You need two things from your Valency account: the
MCP server address and, if Valency gives one, an API key.

1. Sign in at https://hub.valency.io/profile.
2. Find Valency's MCP / API settings (follow the Valency setup guide linked on the
   hackathon Resources page: https://kaliningroup.github.io/mic_hackathon_3/resources/).
   Copy:
   - the **MCP server URL** (it usually ends in `/mcp`), and
   - the **API key or token**, if one is shown.
   If you only see a command to run (for example something starting with `npx`),
   copy that command instead of a URL.
   If you can't find either, ask the organisers on Slack or Zoom (7:30 PM–3:30 AM
   IST): "Where do we get the Valency MCP server URL and API key for the hackathon?"
3. Set them in the terminal (never put them in a file you commit):

   macOS/Linux:
   ```
   export VALENCY_MCP_URL="https://<the-url-you-copied>"
   export VALENCY_API_KEY="<your-key>"        # skip if there is no key
   ```
   Windows PowerShell:
   ```
   $env:VALENCY_MCP_URL="https://<the-url-you-copied>"
   $env:VALENCY_API_KEY="<your-key>"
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

Alternative: send me the MCP server URL in the chat (the URL is not secret). I will
then open a secure form for the API key, so the key never appears in the chat, and
run the check and the online evaluation from here.

---

## 2. SPM digital twin (University of Tennessee, DTMicroscope)

The adapter is ready: `src/twin_adapter.py` makes the twin act as our AFM.
You run the twin's server; our code connects to it.

1. Install the twin (in the same environment, or a separate one):
   ```
   pip install pyro5 scifireaders sidpy pynsid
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

What this proves: our planner's "AFM" action can be served by an independent
digital twin with real-instrument artefacts (tip shape, PID lag). Next step (not done
yet): render the survey BSD/EDS from the twin's surface, so the whole closed loop is
scored against the twin rather than our phantom.

---

## 3. SEM twin (INL Virtual SEM Simulator, or EDMORE)

We found no public code or API documentation for it, so there is no adapter yet.

1. Ask the organisers or the INL team (Aguiam, Santos) on Slack:
   "Is there an API endpoint and documentation for the Virtual SEM Simulator? We
   want to request a scan of a box (x, y, width in µm; BSE/SE/EDS) from code."
2. Send me whatever they give you (a link, notebook or Python package). An adapter
   is one class with `acquire(action_id, X_um, Y_um)`, like the AFM one.
3. Or use the EDMORE SEM twin (HU Berlin): install it from
   https://github.com/ben-mengz/EDMORE/releases/tag/v0.4.1 (Linux: the one-line
   `run-linux.sh` command in its README), start the SEM twin, and send me the address
   of its HTTP API plus one example call from its cookbook
   (https://ben-mengz.github.io/EDMORE/cookbook-README.html). I'll write the adapter.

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

- [ ] Record the voice-over for the ~2-minute video (script: `docs/VIDEO_SCRIPT.md`,
      captions: `docs/video/captions.srt`).
- [ ] Paste `docs/SUMMARY.md` into the Google Doc summary; check it is 2 pages.
- [ ] Make sure the GitHub repository is visible to the judges.
- [ ] Submit the video, summary link and code link on the hackathon form.
