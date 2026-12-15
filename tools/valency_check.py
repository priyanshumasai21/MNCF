"""Check the live Valency MCP connection before running the co-pilot online.

Usage:
    VALENCY_MCP_URL=https://mcp.valency.io/ VALENCY_API_KEY=<token> python tools/valency_check.py
    python tools/valency_check.py --query "BSD Z contrast brass Cu Zn"

It lists the server's tools, runs one literature search through the same
``ValencyMCPProvider`` the pipeline uses, and prints the parsed references.
Exit code 0 means the co-pilot will cite live Valency results; 1 means it will
fall back to the offline knowledge base.
"""
from __future__ import annotations

import argparse
import asyncio
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src.agent_copilot import ValencyMCPProvider  # noqa: E402


async def _list_tools(p: ValencyMCPProvider) -> list[str]:
    from mcp import ClientSession
    if p.url:
        from mcp.client.streamable_http import create_mcp_http_client, streamable_http_client
        headers = {"Authorization": f"Bearer {p.api_key}"} if p.api_key else None
        async with create_mcp_http_client(headers=headers) as http:
            async with streamable_http_client(p.url, http_client=http) as (r, w):
                async with ClientSession(r, w) as s:
                    await s.initialize()
                    names = [t.name for t in (await s.list_tools()).tools]
                    if "list_sources" in names:  # Valency: proves authenticated tool calls
                        r = await s.call_tool("list_sources", {})
                        txt = " ".join(getattr(c, "text", "") for c in r.content)
                        err = getattr(r, "is_error", getattr(r, "isError", False))
                        print("list_sources:", "ERROR" if err else "", txt[:300])
                    return names
    import shlex
    from mcp import StdioServerParameters
    from mcp.client.stdio import stdio_client
    argv = shlex.split(p.command)
    async with stdio_client(StdioServerParameters(command=argv[0], args=argv[1:])) as (r, w):
        async with ClientSession(r, w) as s:
            await s.initialize()
            return [t.name for t in (await s.list_tools()).tools]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--query", default="four-quadrant backscattered electron topography "
                                        "reconstruction compared with AFM")
    ap.add_argument("-k", type=int, default=3)
    a = ap.parse_args()
    p = ValencyMCPProvider.from_env()
    if p is None:
        print("VALENCY_MCP_URL or VALENCY_MCP_COMMAND is not set.")
        return 1
    print(f"server: {p.url or p.command}  (API key {'set' if p.api_key else 'not set'})")
    try:
        tools = asyncio.run(asyncio.wait_for(_list_tools(p), p.timeout_s))
        print("tools:", ", ".join(tools) or "(none)")
        refs = p.search(a.query, [], a.k)
    except Exception as e:  # report the real reason; the pipeline would fall back
        while isinstance(e, BaseExceptionGroup) and e.exceptions:
            e = e.exceptions[0]
        print(f"FAILED: {type(e).__name__}: {e}")
        return 1
    print(f"tool used: {p.tool}\nquery: {a.query}\nreferences: {len(refs)}")
    for r in refs:
        print(f"- {r.citation}" + (f"\n  {r.url}" if r.url else ""))
    return 0 if refs else 1


if __name__ == "__main__":
    raise SystemExit(main())
