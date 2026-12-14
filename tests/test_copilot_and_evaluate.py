"""Co-pilot (offline mode), report reproducibility, MCP parsing, evaluate.py end to end."""

import json

import pytest

from src.agent_copilot import (KNOWLEDGE_BASE, Copilot, LLMReasoner, OfflineLiteratureProvider,
                               ValencyMCPProvider, default_provider)


def test_offline_retrieval_is_system_specific():
    prov = OfflineLiteratureProvider()
    brass = prov.search("brass phase boundary point_eds", ["brass", "phase boundary"], k=5)
    assert brass and all("ps_ldpe" not in r.tags and "nb3sn" not in r.tags for r in brass)
    nb = prov.search("nb3sn void", ["nb3sn", "void / pit"], k=5)
    assert any("nb3sn" in r.tags for r in nb)


def test_knowledge_base_entries_complete():
    ids = [r.ref_id for r in KNOWLEDGE_BASE]
    assert len(ids) == len(set(ids))
    for r in KNOWLEDGE_BASE:
        assert r.citation and len(r.claim) > 30 and r.source == "curated-offline"
        assert r.to_dict()["verified"] is False


def test_valency_result_parsing():
    js = json.dumps({"results": [{"title": "BSE topography", "authors": ["A. B", "C. D"],
                                  "year": 2020, "doi": "10.1/x", "abstract": "abc"}]})
    refs = ValencyMCPProvider._parse(js, "q")
    assert refs[0].source == "valency-mcp" and "10.1/x" in refs[0].citation
    assert refs[0].url == "https://doi.org/10.1/x"
    assert ValencyMCPProvider._parse("plain text answer", "q")[0].claim == "plain text answer"


def test_provider_falls_back_offline_on_error(monkeypatch):
    monkeypatch.setenv("VALENCY_MCP_URL", "http://127.0.0.1:9/mcp")  # nothing listens here
    prov = default_provider(offline=False)
    prov.primary.timeout_s = 3
    refs = prov.search("brass phase boundary", ["brass", "phase boundary"], k=3)
    assert refs and all(r.source == "curated-offline" for r in refs)
    assert prov.errors  # the failure is recorded, not hidden


def test_offline_mode_disables_llm(monkeypatch):
    monkeypatch.setenv("ANTHROPIC_API_KEY", "dummy")
    cp = Copilot(offline=True)
    assert cp.reasoner is None and cp.mode == "offline-deterministic"
    assert LLMReasoner.available()


def test_reports_are_reproducible(results, tmp_path):
    res = results["brass"]
    a = Copilot(offline=True).write_report(res, tmp_path / "a", timestamp="T")
    b = Copilot(offline=True).write_report(res, tmp_path / "b", timestamp="T")
    ma, mb = (open(x["metrics"]).read() for x in (a, b))
    assert ma == mb
    assert open(a["report"]).read() == open(b["report"]).read()
    m = json.loads(ma)
    assert len(m["input_sha256"]) == 64 and m["synthetic"] is True
    assert m["rois"] and all(r.get("literature") for r in m["rois"])
    for key in ("registration", "bsd_benchmark", "caveats", "references", "versions"):
        assert m[key]
    md = open(a["report"]).read()
    for h in ("## Registration quality", "## BSD photometric stereo vs AFM",
              "## Ranked measurement plan", "## Caveats", "## References"):
        assert h in md


def test_report_for_sample_without_bsd(results, tmp_path):
    out = Copilot(offline=True).write_report(results["nb3sn"], tmp_path)
    md = open(out["report"]).read()
    assert "no 4-quadrant BSD" in md


def test_evaluate_end_to_end(tmp_path):
    import evaluate
    syn, out = tmp_path / "syn", tmp_path / "rep"
    code = evaluate.main(["--synthetic", "--offline", "--synthetic-dir", str(syn),
                          "--out", str(out), "--samples", "brass", "nb3sn"])
    summary = json.loads((out / "benchmark_summary.json").read_text())
    assert code == 0, [c for s in summary["samples"].values() for c in s["checks"]
                       if not c["passed"]]
    assert summary["passed"] and set(summary["samples"]) == {"brass", "nb3sn"}
    gt = summary["samples"]["brass"]["ground_truth"]["registration"]
    assert all(v["error_um"] <= v["tolerance_um"] for v in gt.values())
    assert (out / "brass_report.md").exists() and list(out.glob("brass_*_overlay.png"))


class _FakeMessages:
    def __init__(self, text, stop="end_turn"):
        self.text, self.stop, self.kwargs = text, stop, None

    def create(self, **kw):
        self.kwargs = kw
        from types import SimpleNamespace as NS
        return NS(stop_reason=self.stop, model=kw["model"],
                  content=[NS(type="thinking", thinking=""), NS(type="text", text=self.text)])


def _fake_client(monkeypatch, msgs):
    import anthropic
    from types import SimpleNamespace as NS
    monkeypatch.setattr(anthropic, "Anthropic", lambda: NS(beta=NS(messages=msgs)))


def test_llm_reasoner_request_and_citation_validation(monkeypatch):
    from src.agent_copilot import Reference
    msgs = _FakeMessages("### What the data show\nGood [R1], bad [R7].")
    _fake_client(monkeypatch, msgs)
    out = LLMReasoner().interpret({"x": 1}, [Reference("a", "cit", "claim")])
    kw = msgs.kwargs
    assert kw["model"] == "claude-opus-5-5" and kw["fallbacks"] == "default"
    assert "server-side-fallback-2026-07-01" in kw["betas"]
    assert kw["output_config"] == {"effort": "medium"} and "thinking" not in kw
    assert out["validation"]["unknown_citations"] == [7]
    assert out["text"].startswith("### What the data show")


def test_llm_refusal_falls_back_to_deterministic(monkeypatch, results, tmp_path):
    _fake_client(monkeypatch, _FakeMessages("", stop="refusal"))
    cp = Copilot(offline=True)
    cp.reasoner = LLMReasoner()
    out = cp.write_report(results["ps_ldpe"], tmp_path, timestamp="T")
    md = open(out["report"]).read()
    assert "### Recommended measurements (in order)" in md  # deterministic text used
    assert any("refused" in n for n in out["metrics_dict"]["copilot"]["notes"])
