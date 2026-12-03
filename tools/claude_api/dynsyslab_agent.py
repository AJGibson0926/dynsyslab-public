"""Run DynSysLab work through the Claude API on prepaid Console credits.

An agent loop (the Anthropic Python SDK's tool runner) with DynSysLab's own MCP server (`dynsyslab-cli mcp`: run_job,
validate_job, plan_job, list_systems, fourier, render_figure, doctor, quickstart, hub) plus three file tools confined to a
workspace folder. Every DynSysLab computation goes through compute jobs, as in the desktop apps.

Spending: the script never buys credits (the API cannot). Set auto-reload OFF in the Console (Settings > Billing) and
the API refuses requests once the prepaid balance is used up; the script then stops cleanly. It also enforces its own
per-run dollar cap (--budget-usd), estimated from the token counts the API returns.

    python tools/claude_api/dynsyslab_agent.py --check
    python tools/claude_api/dynsyslab_agent.py "Solve the Duffing double well from x = 1.2 for 50 time units and plot it"

Setup and safety notes: tools/claude_api/README.md.
"""
from __future__ import annotations

import argparse
import asyncio
import datetime as dt
import json
import os
import shutil
import sys
from pathlib import Path

try:
    import anthropic
    from anthropic import AsyncAnthropic, beta_async_tool
    from anthropic.lib.tools.mcp import async_mcp_tool
    from mcp import ClientSession
    from mcp.client.stdio import StdioServerParameters, stdio_client
except ImportError as error:  # pragma: no cover - setup message
    sys.exit(f"Missing package ({error.name}). Install once:  python -m pip install \"anthropic[mcp]\"")

ROOT = Path(__file__).resolve().parents[2]  # the DynSysLab checkout
MODEL = "claude-opus-5-5"
# USD per million tokens for MODEL: input, output, cache write (5 min), cache read. Refusal fallbacks can run another
# model; the estimate uses the higher Opus-tier rates ($5 / $25) for all tokens so the cap stays conservative.
PRICE = {"input": 5.0, "output": 25.0, "cache_write": 6.25, "cache_read": 0.50}
READABLE = ["docs", "examples", "resources", "research", "ARCHITECTURE.md", "AGENTS.md", "README.md", "CHANGELOG.md"]

SYSTEM = """You run DynSysLab work for its author, a dynamical-systems researcher, through DynSysLab's own tools.
- Every computation is a compute job (schema dynsyslab.compute-job/v1): solve, postprocess, experiment, job_group. Write
  jobs as JSON, check them with validate_job or plan_job, then run_job. Use the pipeline only: no ad-hoc scripts.
- Pass archive_root = the workspace's "archives" folder to run_job unless the user names another.
- Read docs before guessing: docs/START_HERE.md, ARCHITECTURE.md, docs/architecture/*.md (jobs, post-processing, KROMs),
  research/*/README.md and job files from earlier studies.
- Write files only in the workspace. You cannot edit DynSysLab's source; if a capability is missing, say so.
- Report results with numbers, archive paths and figure paths; say plainly what failed or was not verified.
Workspace: {workspace}"""


class Budget:
    """Running cost estimate from response.usage; stops the run at the cap."""

    def __init__(self, cap: float):
        self.cap, self.spent, self.tokens = cap, 0.0, {"input": 0, "output": 0, "cache_write": 0, "cache_read": 0}

    def add(self, usage) -> None:
        counts = {"input": usage.input_tokens or 0, "output": usage.output_tokens or 0,
                  "cache_write": getattr(usage, "cache_creation_input_tokens", 0) or 0,
                  "cache_read": getattr(usage, "cache_read_input_tokens", 0) or 0}
        for key, value in counts.items():
            self.tokens[key] += value
            self.spent += value * PRICE[key] / 1e6

    @property
    def exhausted(self) -> bool:
        return self.spent >= self.cap


def confined(path: str, roots: list[Path]) -> Path:
    """Resolve `path` (relative to the checkout) and require it to lie under one of `roots`."""
    candidate = (ROOT / path).resolve() if not Path(path).is_absolute() else Path(path).resolve()
    for root in roots:
        try:
            candidate.relative_to(root.resolve())
            return candidate
        except ValueError:
            continue
    raise PermissionError(f"{path} is outside the allowed folders")


def file_tools(workspace: Path):
    readable = [ROOT / name for name in READABLE] + [workspace]

    @beta_async_tool
    async def read_text(path: str, max_chars: int = 60000) -> str:
        """Read a text file (docs, examples, research notes, job files, or anything in the workspace).

        Args:
            path: Path relative to the DynSysLab checkout, or absolute inside the workspace.
            max_chars: Maximum characters to return.
        """
        target = confined(path, readable)
        text = target.read_text(encoding="utf-8", errors="replace")
        return text[:max_chars] + (f"\n[truncated: {len(text)} characters]" if len(text) > max_chars else "")

    @beta_async_tool
    async def list_dir(path: str = ".") -> str:
        """List a folder in the readable areas or the workspace.

        Args:
            path: Folder relative to the checkout (e.g. docs/architecture) or the workspace path.
        """
        target = confined(path, readable + [ROOT])
        if target == ROOT.resolve():
            return "\n".join(READABLE + [str(workspace)])
        return "\n".join(sorted(p.name + ("/" if p.is_dir() else "") for p in target.iterdir())[:500])

    @beta_async_tool
    async def write_text(path: str, content: str) -> str:
        """Write a text file inside the workspace (job JSON, notes, reports).

        Args:
            path: File name or path relative to the workspace.
            content: The full file content.
        """
        target = confined(str(workspace / path), [workspace])
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(content, encoding="utf-8")
        return f"wrote {target}"

    return [read_text, list_dir, write_text]


def find_cli(explicit: str | None) -> str:
    for candidate in [explicit, os.environ.get("DYNSYSLAB_CLI"),
                      str(ROOT / "build/native-suite-fast/bin/dynsyslab-cli.exe"),
                      shutil.which("dynsyslab-cli"), shutil.which("dynsyslab_cli")]:
        if candidate and Path(candidate).exists():
            return candidate
    sys.exit("dynsyslab-cli not found: build it, install a release, or pass --cli / set DYNSYSLAB_CLI")


async def check(client: AsyncAnthropic, model: str) -> int:
    """Verify the key and model without generating tokens (the Models API is not billed)."""
    try:
        info = await client.models.retrieve(model)
    except anthropic.AuthenticationError:
        print("The API key was rejected. Create one in the Console (API keys) and set ANTHROPIC_API_KEY.")
        return 2
    except anthropic.APIConnectionError as error:
        print(f"Could not reach the API: {error}")
        return 2
    print(f"OK: key accepted; {info.id} available ({info.display_name}). No tokens were used.")
    return 0


async def run(task: str, args) -> int:
    workspace = Path(args.workspace or ROOT / "research" / "api-runs" / dt.datetime.now().strftime("%Y-%m-%d-%H%M%S")).resolve()
    (workspace / "archives").mkdir(parents=True, exist_ok=True)
    log = (workspace / "session.jsonl").open("a", encoding="utf-8")
    budget = Budget(args.budget_usd)
    client = AsyncAnthropic(max_retries=2)  # retries 429/5xx only; a billing error is never retried
    server = StdioServerParameters(command=find_cli(args.cli), args=["mcp"])
    print(f"workspace: {workspace}\nbudget cap: ${args.budget_usd:.2f} (estimated from token counts)")
    async with stdio_client(server) as (read, write):
        async with ClientSession(read, write) as mcp_client:
            await mcp_client.initialize()
            listed = await mcp_client.list_tools()
            tools = [async_mcp_tool(t, mcp_client) for t in listed.tools] + file_tools(workspace)
            runner = client.beta.messages.tool_runner(
                model=args.model, max_tokens=16000, max_iterations=args.max_turns,
                system=SYSTEM.format(workspace=workspace), tools=tools,
                thinking={"type": "adaptive"}, output_config={"effort": args.effort},
                cache_control={"type": "ephemeral"},
                betas=["server-side-fallback-2026-07-01"], fallbacks="default",
                messages=[{"role": "user", "content": task}],
            )
            final = None
            try:
                async for message in runner:
                    budget.add(message.usage)
                    final = message
                    log.write(json.dumps({"time": dt.datetime.now().isoformat(), "stop_reason": message.stop_reason,
                                          "usage": message.usage.model_dump(), "content": [b.model_dump() for b in message.content]},
                                         default=str) + "\n")
                    for block in message.content:
                        if block.type == "text" and block.text.strip():
                            print(block.text)
                        elif block.type == "tool_use":
                            print(f"  [tool] {block.name}")
                    print(f"  [spent so far ~${budget.spent:.3f}]")
                    if budget.exhausted:
                        print(f"Stopped: the run reached its ${args.budget_usd:.2f} cap. Raise --budget-usd to continue.")
                        return 4
            except anthropic.RateLimitError as error:
                # 429: rate limits, or a tier spend cap (error_code enforced_spend_limit_reached).
                print(f"Stopped: rate or spend limit reached after retries ({error.message}).")
                return 5
            except anthropic.APIStatusError as error:
                # Billing stops are final: 402 billing_error; 400 "credit balance is too low" (balance used up) or
                # "reached your specified API usage limits" (your Console spend limit). Never retried.
                text = str(error).lower()
                if error.status_code == 402 or "credit balance" in text or "usage limits" in text:
                    print("Stopped: the Console credit balance or spend limit is used up. Nothing more is billed "
                          "while auto-reload is off.")
                    return 3
                if error.status_code in (401, 403):
                    print(f"Stopped: the API refused the key ({error.message}). Check the key and its workspace.")
                    return 2
                raise
            if final is not None and final.stop_reason == "refusal":
                print("The model declined this request.")
            print(f"done: ~${budget.spent:.3f} estimated, tokens {budget.tokens}; log {workspace / 'session.jsonl'}")
            return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("task", nargs="?", help="what to do, in words (or --task-file)")
    parser.add_argument("--task-file", help="read the task from a text file")
    parser.add_argument("--check", action="store_true", help="verify the key and model without spending tokens")
    parser.add_argument("--budget-usd", type=float, default=5.0, help="stop this run once the estimated cost reaches this (default 5)")
    parser.add_argument("--max-turns", type=int, default=60, help="maximum model turns (default 60)")
    parser.add_argument("--model", default=MODEL)
    parser.add_argument("--effort", default="high", choices=["low", "medium", "high", "xhigh", "max"])
    parser.add_argument("--workspace", help="folder for jobs, archives and the log (default research/api-runs/<time>)")
    parser.add_argument("--cli", help="path of dynsyslab-cli (default: the build, then PATH)")
    args = parser.parse_args()
    client = AsyncAnthropic()
    if args.check:
        return asyncio.run(check(client, args.model))
    task = Path(args.task_file).read_text(encoding="utf-8") if args.task_file else args.task
    if not task:
        parser.error("give a task, --task-file or --check")
    return asyncio.run(run(task, args))


if __name__ == "__main__":
    sys.exit(main())
