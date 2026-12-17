"""AI co-pilot: literature grounding, reasoning and reproducible reports.

Three layers, each optional except the last:

1. **Literature provider**
   * :class:`ValencyMCPProvider` queries a Valency MCP server (streamable HTTP or stdio)
     through the official ``mcp`` Python SDK.
   * :class:`OfflineLiteratureProvider` is a curated knowledge base of standard
     references. Every entry is labelled ``curated-offline`` and marked "verify".
2. **Reasoner** (:class:`LLMReasoner`). Claude writes an interpretation that may only
   use the computed facts and the retrieved references. It is enabled only when
   credentials exist and ``offline`` is False.
3. **Deterministic report writer** (:class:`Copilot`). It writes
   ``reports/<sample>_report.md`` and ``reports/<sample>_metrics.json``. Apart from
   the timestamp, the files depend only on the inputs, so they are byte-reproducible.

Configuration (environment variables):

======================  =====================================================
``VALENCY_MCP_URL``     streamable-HTTP endpoint of the Valency MCP server
                        (Valency MCP Bond: ``https://mcp.valency.io/``)
``VALENCY_MCP_COMMAND`` alternatively a stdio command, e.g. ``npx valency-mcp``
``VALENCY_MCP_TOOL``    tool name (default: first tool whose name has "search")
``VALENCY_API_KEY``     bearer token for the HTTP endpoint (Valency Hub → Settings →
                        Access tokens: https://hub.valency.io/settings/access-tokens)
``MNCF_LLM_MODEL``      Claude model (default ``claude-opus-5-5``)
``MNCF_OFFLINE=1``      force offline mode
======================  =====================================================
"""

from __future__ import annotations

import asyncio
import datetime as _dt
import json
import os
import platform
import re
import shlex
import shutil
from dataclasses import dataclass, field
from pathlib import Path
from typing import Protocol

import numpy as np

from .bsd_geometry import CLASS_LABELS
from .pipeline import SampleResult, input_hash, jsonable

__all__ = ["Reference", "OfflineLiteratureProvider", "ValencyMCPProvider", "LLMReasoner",
           "Copilot", "KNOWLEDGE_BASE", "default_provider"]

SCHEMA_VERSION = "1.0"


# --------------------------------------------------------------------------- literature
@dataclass(frozen=True)
class Reference:
    ref_id: str
    citation: str
    claim: str
    tags: tuple[str, ...] = ()
    source: str = "curated-offline"
    url: str | None = None

    def to_dict(self) -> dict:
        return {"ref_id": self.ref_id, "citation": self.citation, "claim": self.claim,
                "source": self.source, "url": self.url,
                "verified": self.source != "curated-offline"}


def _R(i, cit, claim, *tags):
    return Reference(i, cit, claim, tuple(tags))


#: Curated, offline knowledge base. The claims are textbook-level, but they were
#: written from memory: the report marks them "verify before citing".
KNOWLEDGE_BASE: list[Reference] = [
    _R("goldstein2018", "Goldstein J.I. et al., Scanning Electron Microscopy and X-Ray "
       "Microanalysis, 4th ed., Springer (2018).",
       "The BSE yield rises monotonically with mean atomic number Z, so summed BSD signal "
       "is a Z (composition) map. A split detector also picks up topographic contrast "
       "from surface tilt. The EDS analytical volume is ~1 µm at 15-20 kV, which limits "
       "how small a point analysis can be.",
       "bsd", "composition", "eds", "zoom_bsd", "point_eds", "eds_map", "general"),
    _R("reimer1998", "Reimer L., Scanning Electron Microscopy: Physics of Image Formation "
       "and Microanalysis, 2nd ed., Springer (1998).",
       "With opposing BSE detector segments, the difference signal is roughly proportional "
       "to the local surface slope and the sum signal to material contrast. This is the "
       "basis of multi-detector BSE topography.",
       "bsd", "topography", "zoom_bsd", "general", "BSD-vs-AFM discrepancy"),
    _R("frankot1988", "Frankot R.T., Chellappa R., A method for enforcing integrability in "
       "shape from shading algorithms, IEEE TPAMI 10(4):439-451 (1988).",
       "Integrating a noisy gradient field by projecting onto the nearest integrable "
       "surface in the Fourier domain. Absolute height and tilt are unconstrained.",
       "topography", "integration", "general"),
    _R("villarrubia1997", "Villarrubia J.S., Algorithms for scanned probe microscope image "
       "simulation, surface reconstruction, and tip estimation, J. Res. NIST 102(4):425 "
       "(1997).",
       "AFM height is a dilation of the true surface by the tip. Steep, narrow features "
       "(pits, voids) appear shallower and wider than they are.",
       "afm", "topography", "void / pit", "general"),
    _R("maes1997", "Maes F. et al., Multimodality image registration by maximization of "
       "mutual information, IEEE TMI 16(2):187-198 (1997).",
       "Mutual-information criteria register images whose intensities are related "
       "non-linearly, as between modalities.",
       "registration", "general"),
    _R("studholme1999", "Studholme C., Hill D.L.G., Hawkes D.J., An overlap invariant "
       "entropy measure of 3D medical image alignment, Pattern Recognit. 32:71-86 (1999).",
       "Normalised mutual information (H(A)+H(B))/H(A,B) is insensitive to the overlap "
       "between the images.", "registration", "general"),
    _R("bookstein1989", "Bookstein F.L., Principal warps: thin-plate splines and the "
       "decomposition of deformations, IEEE TPAMI 11(6):567-585 (1989).",
       "Thin-plate splines interpolate sparse displacements with minimum bending energy. "
       "They are used here for residual scan drift.", "registration", "general"),
    _R("wang2004", "Wang Z. et al., Image quality assessment: from error visibility to "
       "structural similarity, IEEE TIP 13(4):600-612 (2004).",
       "SSIM compares local luminance, contrast and structure.", "metrics", "general"),
    # ---- brass
    _R("massalski1990", "Massalski T.B. (ed.), Binary Alloy Phase Diagrams, 2nd ed., ASM "
       "International (1990): Cu-Zn system.",
       "Cu-Zn has fcc α up to ~38 wt% Zn and bcc β' near 45-50 wt% Zn. α/β' duplex brasses "
       "show phase boundaries with a few wt% Zn contrast.",
       "brass", "phase boundary", "EDS gradient", "composition"),
    _R("brass_z", "Atomic numbers Cu (Z=29) and Zn (Z=30); see Goldstein et al. (2018) for "
       "the BSE coefficient η(Z).",
       "Because ΔZ = 1, Cu-Zn BSE composition contrast is only ~1 % per 10 wt% Zn. "
       "Electron channelling (grain orientation) and topography can be as strong, so "
       "EDS K-line maps (Cu Kα 8.05 keV, Zn Kα 8.64 keV) are needed to confirm a phase.",
       "brass", "bsd", "phase boundary", "composition", "point_eds", "eds_map",
       "inclusion / particle"),
    # ---- polymer blend
    _R("utracki2002", "Utracki L.A. (ed.), Polymer Blends Handbook, Kluwer (2002).",
       "PS/PE blends are immiscible and form droplet-in-matrix morphologies whose domain "
       "size depends on composition and processing.",
       "ps_ldpe", "inclusion / particle", "mechanical contrast", "phase boundary"),
    _R("brandrup1999", "Brandrup J., Immergut E.H., Grulke E.A. (eds.), Polymer Handbook, "
       "4th ed., Wiley (1999).",
       "Glassy PS (E ~3 GPa) is about an order of magnitude stiffer than LDPE "
       "(E ~0.1-0.3 GPa), so nanomechanical maps separate the phases even where SEM/BSD "
       "contrast is weak.",
       "ps_ldpe", "mechanical contrast", "fire", "afm"),
    _R("polymer_sem", "Goldstein et al. (2018), chapters on low-Z and beam-sensitive "
       "specimens.",
       "Hydrocarbon polymers have almost identical mean Z, so BSD 'composition' contrast "
       "between PS and LDPE is mostly charging, density and topography. EDS sees only C "
       "(and O after oxidation) and damages the beam-sensitive surface.",
       "ps_ldpe", "bsd", "eds", "zoom_bsd", "point_eds", "BSD-vs-AFM discrepancy"),
    # ---- Nb3Sn
    _R("godeke2006", "Godeke A., A review of the properties of Nb3Sn and their variation "
       "with A15 composition, morphology and strain state, Supercond. Sci. Technol. "
       "19:R68-R80 (2006).",
       "Nb3Sn A15 layers form by Sn diffusion. Sn content varies from ~18 to 25 at% across "
       "the layer and sets Tc and Hc2, so composition gradients across filaments directly "
       "affect performance.",
       "nb3sn", "EDS gradient", "phase boundary", "point_eds", "eds_map"),
    _R("nb3sn_voids", "Godeke (2006) and references therein on internal-tin and PIT wire "
       "architectures.",
       "Reaction heat treatments can leave Kirkendall voids in former Sn-rich cores. A Ta or "
       "Nb diffusion barrier separates the filament pack from the stabilising Cu.",
       "nb3sn", "void / pit", "inclusion / particle", "afm"),
    _R("nb3sn_lines", "X-ray line energies (e.g. Goldstein et al. 2018, appendix).",
       "Ta Mα (1.71 keV) overlaps Si Kα (1.74 keV), and Nb Lα (2.17 keV) is close to Mo/"
       "Zr lines. Peak deconvolution or K/L-line choice is needed before reading Ta/Si "
       "maps quantitatively.",
       "nb3sn", "eds", "EDS gradient", "eds_map", "point_eds"),
]


SAMPLE_TAGS = {"brass", "ps_ldpe", "nb3sn"}


class LiteratureProvider(Protocol):
    name: str

    def search(self, query: str, tags: list[str], k: int = 3) -> list[Reference]: ...


class OfflineLiteratureProvider:
    """Tag-overlap retrieval over :data:`KNOWLEDGE_BASE` (deterministic)."""

    name = "offline-curated"

    def __init__(self, kb: list[Reference] | None = None):
        self.kb = kb or KNOWLEDGE_BASE

    def search(self, query: str, tags: list[str], k: int = 3) -> list[Reference]:
        q = set(t.lower() for t in tags) | set(re.findall(r"[a-z0-9_]+", query.lower()))
        systems = q & SAMPLE_TAGS
        scored = []
        for i, r in enumerate(self.kb):
            rt = set(t.lower() for t in r.tags)
            if rt & SAMPLE_TAGS and not rt & systems:
                continue  # never cite polymer physics for a brass ROI
            s = len(q & rt) + (0.5 if "general" not in rt else 0.0)
            if s > 0.5:
                scored.append((-s, i, r))
        scored.sort()
        return [r for _, _, r in scored[:k]]


class ValencyMCPProvider:
    """Literature search through a Valency MCP server using the ``mcp`` SDK.

    The result text is parsed leniently: as JSON (a list of records with
    title/authors/year/doi/abstract) if possible, otherwise as one text snippet.
    """

    name = "valency-mcp"

    def __init__(self, url: str | None = None, command: str | None = None,
                 tool: str | None = None, api_key: str | None = None, timeout_s: float = 30):
        self.url, self.command = url, command
        self.tool, self.api_key, self.timeout_s = tool, api_key, timeout_s
        self._cache: dict[str, list[Reference]] = {}
        if not (url or command):
            raise ValueError("ValencyMCPProvider needs a url or a command")

    @classmethod
    def from_env(cls) -> "ValencyMCPProvider | None":
        url, cmd = os.environ.get("VALENCY_MCP_URL"), os.environ.get("VALENCY_MCP_COMMAND")
        if not (url or cmd):
            return None
        return cls(url=url, command=cmd, tool=os.environ.get("VALENCY_MCP_TOOL"),
                   api_key=os.environ.get("VALENCY_API_KEY"))

    async def _session_call(self, query: str) -> list[Reference]:
        from mcp import ClientSession
        if self.url:
            from mcp.client.streamable_http import create_mcp_http_client, streamable_http_client
            headers = {"Authorization": f"Bearer {self.api_key}"} if self.api_key else None
            async with create_mcp_http_client(headers=headers) as http:
                async with streamable_http_client(self.url, http_client=http) as (r, w):
                    async with ClientSession(r, w) as s:
                        return await self._query(s, query)
        from mcp import StdioServerParameters
        from mcp.client.stdio import stdio_client
        argv = shlex.split(self.command)
        params = StdioServerParameters(command=argv[0], args=argv[1:])
        async with stdio_client(params) as (r, w):
            async with ClientSession(r, w) as s:
                return await self._query(s, query)

    async def _query(self, s, query: str) -> list[Reference]:
        await s.initialize()
        if not self.tool or not getattr(self, "_arg", None):
            tools = {t.name: t for t in (await s.list_tools()).tools}
            if not tools:
                raise RuntimeError("Valency MCP server exposes no tools")
            tool = self.tool or next(
                (n for n in PREFERRED_TOOLS if n in tools),
                next((n for n in tools if "search" in n.lower()), next(iter(tools))))
            self.tool, self._arg = tool, _query_arg(getattr(tools.get(tool), "inputSchema", None))
        res = await s.call_tool(self.tool, {self._arg: query})
        texts = [c.text for c in getattr(res, "content", []) if getattr(c, "text", None)]
        return self._parse("\n".join(texts), query)

    @staticmethod
    def _parse(text: str, query: str) -> list[Reference]:
        try:
            data = json.loads(text)
        except (json.JSONDecodeError, TypeError):
            data = None
        if isinstance(data, dict):
            data = data.get("results") or data.get("papers") or data.get("items") or [data]
        refs = []
        if isinstance(data, list):
            for i, d in enumerate(data):
                if not isinstance(d, dict):
                    continue
                title = d.get("title") or d.get("name") or "untitled"
                au = d.get("authors") or ""
                if isinstance(au, list):
                    au = ", ".join(a if isinstance(a, str) else a.get("name", "") for a in au[:3])
                year, doi = d.get("year", ""), d.get("doi")
                cit = f"{au} ({year}). {title}." + (f" doi:{doi}" if doi else "")
                claim = (d.get("abstract") or d.get("snippet") or d.get("summary") or "")[:400]
                refs.append(Reference(f"valency{i}", cit.strip(), claim, (), "valency-mcp",
                                      d.get("url") or (f"https://doi.org/{doi}" if doi else None)))
        elif text.strip():
            refs.append(Reference("valency0", f"Valency MCP result for '{query}'",
                                  text.strip()[:600], (), "valency-mcp"))
        return refs

    def search(self, query: str, tags: list[str], k: int = 3) -> list[Reference]:
        if query not in self._cache:
            self._cache[query] = asyncio.run(
                asyncio.wait_for(self._session_call(query), self.timeout_s))
        return self._cache[query][:k]


#: Valency MCP Bond tools, best first (https://docs.valency.io/reference/endpoints/)
PREFERRED_TOOLS = ("semantic_search_papers", "search_by_abstract", "search_by_title")


def _query_arg(schema: dict | None) -> str:
    """Name of the free-text argument in a tool's JSON input schema (default "query")."""
    props = (schema or {}).get("properties") or {}
    for name in ("query", "q", "text", "search", "prompt", "keywords"):
        if name in props:
            return name
    req = [n for n in (schema or {}).get("required", [])
           if (props.get(n) or {}).get("type") == "string"]
    return req[0] if req else "query"


class FallbackProvider:
    """Try the primary provider; on any error use the offline knowledge base."""

    def __init__(self, primary: LiteratureProvider | None, offline: OfflineLiteratureProvider):
        self.primary, self.offline = primary, offline
        self.errors: list[str] = []
        self.name = primary.name + "+offline" if primary else offline.name

    def search(self, query: str, tags: list[str], k: int = 3) -> list[Reference]:
        out: list[Reference] = []
        if self.primary is not None and not self.errors:
            try:
                out = self.primary.search(query, tags, k)
            except Exception as e:  # network, auth, protocol: degrade gracefully
                self.errors.append(f"{type(e).__name__}: {e}")
        # Always add curated physics context so every claim has a citation.
        seen = {r.citation for r in out}
        out += [r for r in self.offline.search(query, tags, k) if r.citation not in seen]
        return out


def default_provider(offline: bool = False) -> FallbackProvider:
    primary = None if offline else ValencyMCPProvider.from_env()
    return FallbackProvider(primary, OfflineLiteratureProvider())


# --------------------------------------------------------------------------- LLM
def _have_anthropic_credentials() -> bool:
    if os.environ.get("ANTHROPIC_API_KEY") or os.environ.get("ANTHROPIC_AUTH_TOKEN"):
        return True
    cfg = Path(os.environ.get("ANTHROPIC_CONFIG_DIR", Path.home() / ".config" / "anthropic"))
    return cfg.is_dir() and any(cfg.iterdir())


class LLMReasoner:
    """Grounded interpretation with Claude.

    The model sees only the computed facts (JSON) and the numbered references, and must
    cite references as ``[R#]``. Citations that do not match a supplied reference are
    reported in ``validation``. Server-side refusal fallbacks are enabled.
    """

    SYSTEM = (
        "You are a correlative-microscopy analyst writing for hackathon judges and "
        "instrument scientists. Use ONLY the supplied JSON facts and the numbered "
        "references; never invent measurements or citations. Cite references as [R1], "
        "[R2]. Be quantitative and say which numbers come from synthetic data. Write "
        "Markdown with these sections: '### What the data show', '### Composition vs "
        "geometry', '### Recommended measurements (in order)', '### Risks and caveats'. "
        "Keep it under 450 words.")

    def __init__(self, model: str | None = None, effort: str = "medium"):
        self.model = model or os.environ.get("MNCF_LLM_MODEL", "claude-opus-5-5")
        self.effort = effort
        self.last_error: str | None = None

    @staticmethod
    def available() -> bool:
        try:
            import anthropic  # noqa: F401
        except ImportError:
            return False
        return _have_anthropic_credentials()

    def interpret(self, facts: dict, refs: list[Reference]) -> dict | None:
        import anthropic
        reflist = "\n".join(f"[R{i}] {r.citation} :: {r.claim}" for i, r in enumerate(refs, 1))
        prompt = (f"<facts>\n{json.dumps(facts, indent=1)[:60000]}\n</facts>\n"
                  f"<references>\n{reflist}\n</references>\n"
                  "Write the interpretation now.")
        try:
            client = anthropic.Anthropic()
            msg = client.beta.messages.create(
                model=self.model, max_tokens=16000,
                betas=["server-side-fallback-2026-07-01"], fallbacks="default",
                output_config={"effort": self.effort},
                system=self.SYSTEM, messages=[{"role": "user", "content": prompt}])
        except Exception as e:
            self.last_error = f"{type(e).__name__}: {e}"
            return None
        if msg.stop_reason == "refusal":
            self.last_error = "model refused"
            return None
        text = "".join(b.text for b in msg.content if getattr(b, "type", "") == "text").strip()
        cited = sorted({int(n) for n in re.findall(r"\[R(\d+)\]", text)})
        bad = [n for n in cited if not 1 <= n <= len(refs)]
        return {"text": text, "model": getattr(msg, "model", self.model),
                "stop_reason": msg.stop_reason,
                "validation": {"cited": cited, "unknown_citations": bad,
                               "n_references": len(refs)}}


# --------------------------------------------------------------------------- report
def _fmt(v, nd=3):
    if v is None:
        return "–"
    if isinstance(v, float):
        return f"{v:.{nd}g}" if abs(v) < 1e4 else f"{v:.0f}"
    return str(v)


def _frac(res: dict, k: int) -> float:
    return float(res.get("fractions", {}).get(CLASS_LABELS[k], 0.0))


def _versions() -> dict:
    out = {"python": platform.python_version()}
    for m in ("numpy", "scipy", "skimage", "tifffile", "anthropic", "mcp"):
        try:
            out[m] = __import__(m).__version__
        except Exception:
            pass
    return out


@dataclass
class Copilot:
    offline: bool = False
    provider: FallbackProvider | None = None
    reasoner: LLMReasoner | None = None
    notes: list[str] = field(default_factory=list)

    def __post_init__(self):
        self.offline = self.offline or os.environ.get("MNCF_OFFLINE") == "1"
        if self.provider is None:
            self.provider = default_provider(self.offline)
        if self.reasoner is None and not self.offline and LLMReasoner.available():
            self.reasoner = LLMReasoner()

    @property
    def mode(self) -> str:
        return "llm" if self.reasoner is not None else "offline-deterministic"

    # ---- literature grounding per ROI
    def ground_roi(self, roi: dict, sample_type: str) -> list[dict]:
        step = roi["recommended_next_step"]
        top_unc = sorted(roi["uncertainty"]["components"].items(), key=lambda kv: -kv[1])[:2]
        tags = [sample_type, roi["type"], step["action_id"]] + [k for k, _ in top_unc]
        if "bsd_afm_discrepancy" in roi["uncertainty"]["components"]:
            tags.append("BSD-vs-AFM discrepancy")
        query = (f"{sample_type.replace('_', ' ')} {roi['type']} "
                 f"{step['modality']} correlative microscopy")
        return [r.to_dict() for r in self.provider.search(query, tags, k=3)]

    # ---- facts
    def facts(self, res: SampleResult) -> dict:
        s = res.sample
        reg = []
        for (fid, name), r in sorted(res.alignment.channel_results.items()):
            sm = r.summary()
            reg.append({"field": fid, "channel": name, "fixed": sm["fixed"],
                        "method": sm["method"], "confidence": sm["confidence"],
                        "correction_um": sm["correction_um"],
                        "rotation_deg": sm["rotation_deg"],
                        "residual_rms_um": sm["residual_rms_um"],
                        "psr": sm.get("psr"), "nmi": sm.get("nmi_after", sm.get("nmi"))})
        for fid, r in sorted(res.alignment.field_results.items()):
            sm = r.summary()
            reg.append({"field": fid, "channel": "<field→parent>", "fixed": sm["fixed"],
                        "method": sm["method"], "confidence": sm["confidence"],
                        "correction_um": sm["correction_um"],
                        "rotation_deg": sm["rotation_deg"],
                        "residual_rms_um": sm["residual_rms_um"],
                        "psr": sm.get("psr"), "nmi": sm.get("nmi_after", sm.get("nmi"))})
        bsd = {fid: b.summary() for fid, b in sorted(res.benchmarks.items())}
        stacks = {fid: {"pixel_um": st.grid.dx, "shape": list(st.grid.shape),
                        "layers": sorted(st.layers),
                        "residual_um_median": float(np.nanmedian(st.residual_um))
                        if np.isfinite(st.residual_um).any() else None,
                        "notes": st.notes}
                  for fid, st in sorted(res.stacks.items())}
        return jsonable({
            "sample_id": s.sample_id, "sample_type": s.sample_type,
            "display_name": getattr(s, "display_name", s.sample_id),
            "hierarchy": s.hierarchy_lines(), "completeness": s.check_completeness(),
            "loader_warnings": list(s.warnings), "registration": reg,
            "alignment_notes": res.alignment.notes, "stacks": stacks,
            "bsd_benchmark": bsd, "plan": res.plan_json()["rois"],
            "timings_s": res.timings_s, "pipeline_errors": res.errors})

    # ---- caveats are computed, not generated
    @staticmethod
    def caveats(facts: dict, synthetic: bool) -> list[str]:
        c = []
        if synthetic:
            c.append("Results come from **synthetic phantoms** with known ground truth, not "
                     "from the challenge data. Numbers show that the method works, not how "
                     "the instrument performs.")
        for r in facts["registration"]:
            if r["method"] == "metadata_only":
                c.append(f"`{r['field']}:{r['channel']}`: image registration was rejected "
                         "(weak or implausible peak), so its initial alignment (stage metadata or the "
                         "group leader's warp) is kept.")
            elif r["confidence"] is not None and r["confidence"] < 0.35:
                c.append(f"`{r['field']}:{r['channel']}`: low registration confidence "
                         f"({r['confidence']:.2f}). Treat sub-µm overlays with caution.")
        for fid, b in facts["bsd_benchmark"].items():
            m = b.get("metrics", {})
            rho = m.get("composition_height_correlation")
            if rho is not None and abs(rho) > 0.5:
                c.append(f"`{fid}`: AFM height correlates with composition (r={rho:.2f}). "
                         "The BSD gain fit can absorb some Z-bias, so the Z-biased fraction is "
                         "a lower bound.")
            fs = m.get("gain_fold_spread")
            if fs is not None and fs > 0.25:
                c.append(f"`{fid}`: the BSD gain differs by {fs:.0%} between the two CV "
                         "folds. Detector response may not be uniform across the field.")
            o = m.get("quadrant_orientation", {})
            if o and (o.get("swap_xy") or o.get("flip_x") or o.get("flip_y")):
                c.append(f"`{fid}`: the BSD quadrant-to-axis assignment was inferred from AFM "
                         f"({o}). Check it against the detector geometry.")
        for e in facts.get("pipeline_errors", []):
            c.append(f"Pipeline: {e}")
        c.append("AFM heights include tip convolution; narrow pits look shallower than "
                 "they are [villarrubia1997].")
        return c

    # ---- deterministic interpretation (used when no LLM)
    @staticmethod
    def deterministic_interpretation(facts: dict) -> str:
        lines = ["### What the data show"]
        reg = [r for r in facts["registration"] if r["method"] != "metadata_only"]
        if reg:
            worst = min(reg, key=lambda r: r["confidence"])
            best = max(reg, key=lambda r: r["confidence"])
            lines.append(f"- {len(reg)} channel/field registrations were accepted. Confidence "
                         f"ranges from {worst['confidence']:.2f} (`{worst['channel']}`) to "
                         f"{best['confidence']:.2f} (`{best['channel']}`).")
        lines.append("### Composition vs geometry")
        any_bm = False
        for fid, b in facts["bsd_benchmark"].items():
            m = b.get("metrics", {})
            fc = m.get("frankot_chellappa")
            if not fc:
                continue
            any_bm = True
            res = b.get("residual", {})
            lines.append(
                f"- `{fid}`: BSD photometric-stereo height vs AFM: RMSE "
                f"{fc['rmse_nm']:.2f} nm (AFM rms {fc['afm_rms_nm']:.2f} nm), r = "
                f"{fc['pearson_r']:.3f}, SSIM = {fc['ssim']:.3f}. "
                + (f"After the composition-leak correction (cross-validated): RMSE "
                   f"{m['z_leak_corrected_cv']['rmse_nm']:.2f} nm, r = "
                   f"{m['z_leak_corrected_cv']['pearson_r']:.3f}. " if "z_leak" in m else "")
                + f"Composition explains "
                f"{res.get('residual_variance_explained_by_composition', 0):.0%} of the "
                f"height residual. {_frac(res, 1):.0%} of pixels are Z-biased and "
                f"{_frac(res, 2):.0%} need AFM.")
        if not any_bm:
            lines.append("- No field has both 4-quadrant BSD and AFM, so geometry is judged "
                         "from SE/AFM only.")
        lines.append("### Recommended measurements (in order)")
        for r in facts["plan"][:5]:
            n = r["recommended_next_step"]
            b = n["box_um"]
            lines.append(f"{r['rank']}. **{n['modality']}** on `{r['roi_id']}` ({r['type']}) at "
                         f"x={b['x']:.2f}, y={b['y']:.2f} µm, {b['width']:.2f}×"
                         f"{b['height']:.2f} µm: expected information gain "
                         f"{n['information_gain']:.2f} for ~{n['estimated_cost_min']} min.")
        return "\n".join(lines)

    # ---- write
    def write_report(self, res: SampleResult, out_dir: str | Path = "reports",
                     synthetic: bool | None = None, timestamp: str | None = None) -> dict:
        out = Path(out_dir)
        out.mkdir(parents=True, exist_ok=True)
        facts = self.facts(res)
        if synthetic is None:
            root = Path(res.sample.root)
            synthetic = "synthetic" in str(root).lower() or \
                (root / "ground_truth.json").exists() or \
                (root.parent / "ground_truth.json").exists()
        ts = timestamp or _dt.datetime.now(_dt.timezone.utc).isoformat(timespec="seconds")
        # literature per ROI (deterministic order)
        all_refs: dict[str, Reference | dict] = {}
        for roi in facts["plan"]:
            refs = self.ground_roi(roi, res.sample_type)
            roi["literature"] = refs
            for r in refs:
                all_refs.setdefault(r["citation"], r)
        for r in OfflineLiteratureProvider().search("", [res.sample_type, "registration",
                                                         "topography"], k=6):
            all_refs.setdefault(r.citation, r.to_dict())
        reflist = list(all_refs.values())
        interp, llm_meta = None, None
        if self.reasoner is not None:
            refs_obj = [Reference(r["ref_id"], r["citation"], r["claim"], (), r["source"],
                                  r.get("url")) for r in reflist]
            llm = self.reasoner.interpret(facts, refs_obj)
            if llm:
                interp, llm_meta = llm["text"], {k: v for k, v in llm.items() if k != "text"}
            else:
                self.notes.append(f"LLM unavailable ({self.reasoner.last_error}); used the "
                                  "deterministic interpretation")
        if interp is None:
            interp = self.deterministic_interpretation(facts)
        caveats = self.caveats(facts, synthetic)
        prov = self.provider
        metrics = {
            "schema_version": SCHEMA_VERSION, "generated_utc": ts,
            "sample_id": res.sample.sample_id, "sample_type": res.sample_type,
            "synthetic": synthetic, "input_sha256": input_hash(res.sample),
            "versions": _versions(),
            "copilot": {"mode": self.mode, "literature_provider": prov.name,
                        "literature_errors": prov.errors, "llm": llm_meta,
                        "notes": self.notes},
            **{k: facts[k] for k in ("hierarchy", "completeness", "registration",
                                     "stacks", "bsd_benchmark", "timings_s",
                                     "pipeline_errors")},
            "rois": facts["plan"], "references": reflist, "caveats": caveats,
            "acquisition_costs_min": res.plan.get("acquisition_costs_min"),
            "acquisition_cost_source": res.plan.get("cost_source"),
            "measured_costs": res.plan.get("measured_costs"),
            "sem_frame_bounds": res.plan.get("sem_frame_bounds"),
        }
        mpath = out / f"{res.sample_type}_metrics.json"
        mpath.write_text(json.dumps(jsonable(metrics), indent=2, sort_keys=False))
        md = self._markdown(metrics, interp, reflist)
        rpath = out / f"{res.sample_type}_report.md"
        rpath.write_text(md)
        return {"report": str(rpath), "metrics": str(mpath), "metrics_dict": metrics}

    def _markdown(self, m: dict, interp: str, refs: list[dict]) -> str:
        L = [f"# Correlative microscopy report: {m['sample_type']}",
             "",
             f"- **Generated (UTC):** {m['generated_utc']}",
             f"- **Sample id:** `{m['sample_id']}`"
             + ("  _(synthetic phantom)_" if m["synthetic"] else ""),
             f"- **Input SHA-256:** `{m['input_sha256'][:16]}…`",
             f"- **Co-pilot mode:** {m['copilot']['mode']}; literature: "
             f"{m['copilot']['literature_provider']}",
             f"- **Versions:** " + ", ".join(f"{k} {v}" for k, v in m["versions"].items()),
             f"- **Runtime (s):** " + ", ".join(f"{k} {v}" for k, v in m["timings_s"].items()),
             "", "## Field hierarchy", "", "```", *m["hierarchy"], "```", ""]
        costs = m.get("acquisition_costs_min") or {}
        if costs:
            src = m.get("acquisition_cost_source") or {}
            meas = m.get("measured_costs") or {}
            L += ["## Acquisition times used by the planner", "",
                  "| action | minutes | source |", "|---|---|---|"]
            for k, v in costs.items():
                how = ("measured: " + ", ".join(meas[k]["source"])) if src.get(k) == "measured" \
                    and k in meas else "catalogue estimate"
                if k == "zoom_bsd" and m.get("sem_frame_bounds"):
                    how = m["sem_frame_bounds"]["zoom_bsd_source"]
                L.append(f"| {k} | {v:g} | {how} |")
            L.append("")
            sb = m.get("sem_frame_bounds")
            if sb:
                L += [f"SEM time per pixel sample ≤ {sb['us_per_sample_max']:g} µs (completion-"
                      "timestamp gaps), so an SEM frame as acquired takes at most "
                      + ", ".join(sorted({f"{f['frame_minutes_max']:g} min ({f['pixels']}, "
                                          f"{f['pixel_averages']} avg)" for f in sb["frames"]}))
                      + ".", ""]
        missing = {fid: v.get("missing") for fid, v in m["completeness"].items()
                   if isinstance(v, dict) and v.get("missing")}
        if missing:
            L += ["**Missing expected channels:** " + "; ".join(
                f"{k}: {', '.join(v)}" for k, v in missing.items()), ""]
        L += ["## Registration quality", "",
              "| field | channel | fixed | method | correction (µm) | rot (°) | residual (µm) "
              "| confidence |", "|---|---|---|---|---|---|---|---|"]
        for r in m["registration"]:
            cx, cy = r["correction_um"]
            L.append(f"| {r['field']} | {r['channel']} | {r['fixed']} | {r['method']} | "
                     f"({cx:+.3f}, {cy:+.3f}) | {r['rotation_deg']:+.3f} | "
                     f"{_fmt(r['residual_rms_um'])} | {r['confidence']:.2f} |")
        L += ["", "## BSD photometric stereo vs AFM", ""]
        for fid, b in m["bsd_benchmark"].items():
            mt = b.get("metrics", {})
            if "frankot_chellappa" not in mt:
                L.append(f"- `{fid}`: {b['status']}")
                continue
            L += [f"### `{fid}`", "",
                  "| integrator | RMSE (nm) | RMSE / AFM rms | Pearson r | SSIM |",
                  "|---|---|---|---|---|"]
            for k in ("frankot_chellappa", "poisson", "z_leak_corrected", "z_leak_corrected_cv",
                      "saved_bsd_height_reconstruction"):
                if k in mt and mt[k].get("rmse_nm") is not None:
                    h = mt[k]
                    L.append(f"| {k} | {h['rmse_nm']:.3f} | {h['rmse_rel']:.3f} | "
                             f"{h['pearson_r']:.3f} | {h['ssim']:.3f} |")
            res = b.get("residual", {})
            L += ["", f"- Gain {_fmt(mt.get('gain'))} ({mt.get('gain_mode')}), "
                  f"fold spread {_fmt(mt.get('gain_fold_spread'))}; quadrant orientation "
                  f"{mt.get('quadrant_orientation')}",
                  f"- Composition vs EDS: r = {_fmt(mt.get('composition_vs_eds_pearson'))}",
                  f"- Residual explained by composition (Z-bias): "
                  f"{_fmt(res.get('residual_variance_explained_by_composition'))}; pixel "
                  "classes: " + ", ".join(f"{CLASS_LABELS[k].split(' (')[0]} {_frac(res, k):.1%}"
                                          for k in (0, 1, 2)),
                  ""]
        L += ["## Ranked measurement plan", "",
              "| # | ROI | field | feature | box (µm) | uncertainty | next step | gain/min |",
              "|---|---|---|---|---|---|---|---|"]
        for r in m["rois"]:
            n, b = r["recommended_next_step"], r["box_um"]
            L.append(f"| {r['rank']} | {r['roi_id']} | {r['field_id']} | {r['type']} | "
                     f"({b['x']:.1f}, {b['y']:.1f}) {b['width']:.1f}×{b['height']:.1f} | "
                     f"{r['uncertainty']['total']:.2f} | {n['modality']} | "
                     f"{n['value_per_min']:.3f} |")
        for r in m["rois"][:6]:
            n = r["recommended_next_step"]
            b = n["box_um"]
            ev = ", ".join(f"{k} {v['strength']:.2f}" for k, v in
                           sorted(r["channel_evidence"].items(), key=lambda kv: -kv[1]["strength"]))
            un = ", ".join(f"{k} {v:.2f}" for k, v in
                           sorted(r["uncertainty"]["components"].items(), key=lambda kv: -kv[1]))
            L += ["", f"### {r['roi_id']}: {r['type']} in `{r['field_id']}`",
                  f"- **Evidence:** {ev}", f"- **Uncertainty:** {un}",
                  f"- **Next:** {n['modality']} at x={b['x']:.3f}, y={b['y']:.3f} µm, "
                  f"{b['width']:.3f}×{b['height']:.3f} µm (~{n['estimated_cost_min']} min)",
                  f"- **Why:** {n['justification']}"]
            for lit in r.get("literature", []):
                L.append(f"- **Literature:** {lit['claim']} _({lit['citation']})_")
        L += ["", "## Interpretation", "", interp, "", "## Caveats", ""]
        L += [f"- {c}" for c in m["caveats"]]
        L += ["", "## References", ""]
        for i, r in enumerate(refs, 1):
            tag = "" if r.get("verified") else " _(curated offline entry: verify before citing)_"
            L.append(f"{i}. [R{i}] {r['citation']}{tag}")
        if m["copilot"]["literature_errors"]:
            L += ["", "Literature provider errors (fell back to the offline KB): "
                  + "; ".join(m["copilot"]["literature_errors"])]
        return "\n".join(L) + "\n"
