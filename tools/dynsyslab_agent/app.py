"""DynSysLab Agent: a terminal chat over the Claude Agent SDK, bring-your-own-key.

    DynSysLabAgent                     chat in this terminal
    DynSysLabAgent --check             verify the key and the pipeline, spend nothing
    DynSysLabAgent "task"              run one task and exit
    DynSysLabAgent --forget-key        remove the saved key
    DynSysLabAgent --serve             behind a chat window (the workbench's Assistant): JSON lines on stdin/stdout (serve.py)

In the chat: /status, /update, /tools, /contributions, /cost, /help, /exit. Ctrl+C ends the session."""
from __future__ import annotations

import argparse
import asyncio
import re
import sys
import warnings

from claude_agent_sdk import (AssistantMessage, ClaudeAgentOptions, ClaudeSDKClient, HookMatcher, PermissionResultAllow,
                              PermissionResultDeny, ResultMessage, TextBlock, ToolUseBlock)

from . import __version__, agent_tools, credentials, pipeline
from .guard import PUBLISHING, Policy, pre_tool_hook
from .paths import Layout, layout, owner
from .prompts import ADMIN_APPEND, OWNER_APPEND, SYSTEM_APPEND

MODEL = "claude-opus-5-5"
# Auto-allowed tools still pass the PreToolUse hook, which is the gate; the SDK's shadowing warning does not apply.
warnings.filterwarnings("ignore", message="can_use_tool will not be invoked")
BUILTIN_TOOLS = ["Read", "Glob", "Grep", "Write", "Edit", "Bash", "PowerShell", "WebSearch", "WebFetch", "Agent", "TodoWrite"]
BILLING = ("credit balance", "usage limits", "billing")


async def ask(question: str) -> bool:
    answer = await asyncio.to_thread(input, f"\n? {question} [y/N] ")
    return answer.strip().lower() in ("y", "yes")


def options(lay: Layout, key: str, args, ask=ask, serve=None) -> ClaudeAgentOptions:
    """The agent's options. `ask` answers permission questions (the terminal, or the chat window); `serve`, the window's channel,
    receives open_viewer requests (without one, the Viewer is launched directly)."""
    auto = getattr(args, "auto", False)
    mine = owner()
    admin = bool(getattr(args, "admin", False) and mine.get("repository"))
    policy = Policy(lay, trust_shell=args.trust_shell or auto, owner=mine, admin=admin)
    own_server, own_tools = agent_tools.server(lay, ask, (lambda path: serve.send(type="open_viewer", path=path)) if serve else None)
    integrity_cache = {}

    def integrity():
        if "result" not in integrity_cache or not integrity_cache["result"][0]:
            integrity_cache["result"] = pipeline.verify_core(lay)
        return integrity_cache["result"]

    async def can_use_tool(name, data, context):
        command = str(data.get("command", ""))
        publishing = admin and any(re.search(p, command, re.IGNORECASE) for p in PUBLISHING)
        if auto and not publishing:   # the window's Auto-approve; the guard's refusals still apply before this is reached
            return PermissionResultAllow()
        detail = data.get("command") or data.get("file_path") or data.get("url") or ""
        if await ask(f"Allow {name}: {str(detail)[:400]}"):
            return PermissionResultAllow()
        return PermissionResultDeny(message="The user declined this action.")

    pipeline_tools = ["run_job", "validate_job", "plan_job", "list_systems", "fourier", "render_figure", "doctor", "quickstart"]
    return ClaudeAgentOptions(
        model=args.model,
        cwd=mine["repository"] if admin else str(lay.workspace),
        add_dirs=[str(lay.install / "resources"), str(lay.archives)] + list(mine.values()) + ([str(lay.workspace)] if admin else []),
        tools={"type": "preset", "preset": "claude_code"} if admin else BUILTIN_TOOLS,
        allowed_tools=["Read", "Glob", "Grep", "Write", "Edit", "TodoWrite", "WebSearch", "WebFetch", "Agent"]
        + [f"mcp__dynsyslab__{t}" for t in pipeline_tools] + own_tools,
        mcp_servers={"dynsyslab": {"type": "stdio", "command": str(lay.cli), "args": ["mcp"]}, "dynsyslab_agent": own_server},
        strict_mcp_config=True,
        setting_sources=["project"] if admin else [],  # admin: the checkout's CLAUDE.md; otherwise isolated
        system_prompt={"type": "preset", "preset": "claude_code",
                       "append": SYSTEM_APPEND.format(version=pipeline.installed_version(lay), install=lay.install,
                                                      workspace=lay.workspace, archives=lay.archives)
                       + (OWNER_APPEND.format(**{"repository": "", "claude_project": "", **mine}) if mine else "")
                       + (ADMIN_APPEND.format(**{"repository": "", "claude_project": "", **mine}) if admin else "")},
        hooks={"PreToolUse": [HookMatcher(matcher=None, hooks=[pre_tool_hook(policy, integrity)])]},
        can_use_tool=can_use_tool,
        permission_mode="default",
        max_budget_usd=args.budget_usd,
        max_buffer_size=64 * 1024 * 1024,   # large tool results and images exceed the SDK default of 1 MiB
        effort=args.effort,
        thinking={"type": "adaptive"},
        env={"PYTHONUTF8": "1", "PYTHONIOENCODING": "utf-8",   # scripts print Greek letters
             "ANTHROPIC_API_KEY": key, "CLAUDE_AGENT_SDK_CLIENT_APP": f"dynsyslab-agent/{__version__}",
             "CLAUDE_CODE_USE_BEDROCK": "0", "CLAUDE_CODE_USE_VERTEX": "0",
             **({"ANTHROPIC_WORKSPACE_ID": args.console_workspace} if args.console_workspace else {})},
    )


async def turn(client: ClaudeSDKClient, text: str, spent: list[float]) -> bool:
    """Send one message and print the answer. Returns False when billing stopped the session."""
    await client.query(text)
    async for message in client.receive_response():
        if isinstance(message, AssistantMessage):
            for block in message.content:
                if isinstance(block, TextBlock) and block.text.strip():
                    print(block.text)
                elif isinstance(block, ToolUseBlock):
                    print(f"  [{block.name.replace('mcp__dynsyslab__', '').replace('mcp__dynsyslab_agent__', '')}]")
        elif isinstance(message, ResultMessage):
            # total_cost_usd is the engine's running total for the session, not this turn's cost.
            turn_cost = max(0.0, (message.total_cost_usd or spent[0]) - spent[0])
            spent[0] = message.total_cost_usd or spent[0]
            print(f"  [this request ~${turn_cost:.3f}, session ${spent[0]:.3f} of ${getattr(turn, 'budget', 0) or 0:.2f}]")
            if message.is_error:
                detail = " ".join(message.errors or []) + " " + (message.result or "")
                if any(word in detail.lower() for word in BILLING) or message.api_error_status == 402:
                    print("Stopped: the API key's credit balance or spend limit is used up. Nothing more is billed.")
                    return False
                if "not scoped to a workspace" in detail.lower():
                    print("Stopped: this is an organization key. Run DynSysLabAgent --forget-key and use a key created inside a "
                          "Console workspace, or give the workspace ID with --console-workspace wrkspc_...")
                    return False
                if "api key" in detail.lower() or message.api_error_status in (401, 403):
                    print("Stopped: the API refused the key. Check it in the Console (Settings > API keys); "
                          "replace a saved key with --forget-key.")
                    return False
                if message.subtype == "error_max_budget_usd":
                    print(f"Stopped: this session reached its ${message.total_cost_usd:.2f} budget (--budget-usd).")
                    return False
                print(f"[the turn ended with an error: {message.subtype} {detail.strip()[:300]}]")
    return True


def startup(lay: Layout, auto_update: bool) -> None:
    lay.ensure()
    latest = pipeline.latest_release()
    if pipeline.installed_version(lay) is None:
        print(f"No DynSysLab release found at {lay.install}.")
        if latest and input(f"Install DynSysLab {latest['version']} now? [Y/n] ").strip().lower() in ("", "y", "yes"):
            pipeline.install_release(lay, latest)
        if pipeline.installed_version(lay) is None:
            sys.exit("The agent needs an installed pipeline. See the README for install.ps1.")
    elif pipeline.update_available(lay, latest):
        prompt = f"Pipeline update {pipeline.installed_version(lay)} -> {latest['version']} is available. Install now? [Y/n] "
        if auto_update or input(prompt).strip().lower() in ("", "y", "yes"):
            pipeline.install_release(lay, latest)
    if not pipeline.manifest_path(lay).exists():
        pipeline.record_manifest(lay)  # first run: record the current install as the reference
    ok, detail = pipeline.verify_core(lay)
    print(f"DynSysLab Agent {__version__} | pipeline {pipeline.installed_version(lay)} "
          f"({'verified' if ok else 'MODIFIED: ' + detail}) | workspace {lay.workspace}")


async def chat(lay: Layout, key: str, args) -> int:
    spent = [0.0]
    async with ClaudeSDKClient(options(lay, key, args)) as client:
        if args.task:
            return 0 if await turn(client, args.task, spent) else 3
        print("Type a request, or /help. /exit or Ctrl+C quits.")
        while True:
            try:
                text = (await asyncio.to_thread(input, "\n> ")).strip()
            except (EOFError, KeyboardInterrupt):
                break
            if not text:
                continue
            command = text.lower()
            if command in ("/exit", "/quit"):
                break
            if command == "/help":
                print(__doc__)
                continue
            if command == "/cost":
                print(f"This session: ${spent[0]:.3f} (cap ${args.budget_usd:.2f}).")
                continue
            aliases = {"/status": "Call pipeline_status and report it in two lines.",
                       "/update": "Call update_pipeline.", "/tools": "Call list_tools and show the result.",
                       "/contributions": "Call contribution_status and show the result."}
            if not await turn(client, aliases.get(command, text), spent):
                return 3
    print(f"Session cost: ${spent[0]:.3f}")
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="DynSysLabAgent", description="DynSysLab Agent (bring your own Anthropic API key)")
    parser.add_argument("task", nargs="?", help="run one task and exit")
    parser.add_argument("--check", action="store_true", help="verify the key and the pipeline without spending tokens")
    parser.add_argument("--forget-key", action="store_true", help="remove the key saved in Windows Credential Manager")
    parser.add_argument("--budget-usd", type=float, default=5.0, help="stop the session at this estimated cost (default 5)")
    parser.add_argument("--model", default=MODEL)
    parser.add_argument("--effort", default="high", choices=["low", "medium", "high", "xhigh", "max"])
    parser.add_argument("--trust-shell", action="store_true", help="run shell commands without asking each time")
    parser.add_argument("--auto-update", action="store_true", help="install pipeline updates without asking")
    parser.add_argument("--install", help="installed DynSysLab folder (default: from the installer's runtime.json)")
    parser.add_argument("--workspace", help="agent workspace (default: <DynSysLab data folder>\\agent-workspace)")
    parser.add_argument("--install-latest", action="store_true", help="install the latest public release and exit")
    parser.add_argument("--serve", action="store_true", help="run behind a chat window: JSON lines on stdin/stdout")
    parser.add_argument("--console-workspace", help="Console workspace ID for an organization-level key (saved with the key)")
    parser.add_argument("--version", action="version", version=__version__)
    args = parser.parse_args(argv)
    if args.forget_key:
        print("Removed." if credentials.forget() else "No saved key.")
        return 0
    lay = layout(install=args.install, workspace=args.workspace)
    turn.budget = args.budget_usd
    if args.install_latest:   # run with no session open: a session keeps dynsyslab-cli running from the install folder
        latest = pipeline.latest_release()
        if not latest:
            print("The latest release could not be looked up.")
            return 1
        lay.ensure()
        return 0 if pipeline.install_release(lay, latest) else 1
    if args.serve:   # a chat window drives the session; nothing is asked on this console
        from .serve import serve
        lay.ensure()
        if pipeline.installed_version(lay) is not None and not pipeline.manifest_path(lay).exists():
            pipeline.record_manifest(lay)
        return asyncio.run(serve(lay, args))
    startup(lay, args.auto_update)
    key = credentials.api_key(interactive=not args.check)
    if not key:
        print("No API key. Set DYNSYSLAB_ANTHROPIC_KEY or run without --check to enter one.")
        return 2
    from .check import check_key
    if args.console_workspace and credentials.keyring is not None:
        credentials.keyring.set_password(credentials.SERVICE, credentials.WORKSPACE, args.console_workspace)
    args.console_workspace = args.console_workspace or credentials.workspace_id()
    status = check_key(key, args.model, args.console_workspace, quiet=not args.check)   # free: the Models API
    if status == 6 and not args.check:   # an organization key: ask once for its workspace
        args.console_workspace = credentials.ask_workspace()
        if not args.console_workspace:
            return 6
        status = check_key(key, args.model, args.console_workspace, quiet=True)
    if args.check or status != 0:
        if status != 0 and not args.check:
            print("The key could not be used; see above.")
        return status
    try:
        return asyncio.run(chat(lay, key, args))
    except KeyboardInterrupt:
        return 130
