"""`DynSysLabAgent --serve`: the agent behind a chat window (the DynSysLab workbench's Assistant), one JSON object per line.

Window -> agent (stdin)
    {"type": "message", "text": ...}                     a request
    {"type": "permission_reply", "id": n, "allow": b}    the answer to a permission request
    {"type": "set_key", "key": ..., "workspace": ..., "save": b}   the user's API key (never stored by the window)
    {"type": "interrupt"}                                stop the current answer
Agent -> window (stdout)
    {"type": "ready", "version", "pipeline", "verified", "model", "workspace", "budget_usd"}
    {"type": "setup", "reason": ...}                     a key is needed (or was refused); send set_key
    {"type": "text", "text": ...}                        a block of the answer (Markdown)
    {"type": "tool", "name": ..., "detail": ...}         a tool call, for the transcript
    {"type": "image", "path": ...}                       a figure written during the turn
    {"type": "open_viewer", "path": ...}                 open an archive in the DynSysLab Viewer
    {"type": "permission", "id": n, "tool": ..., "detail": ...}
    {"type": "usage", "input_tokens", "output_tokens", "cache_read_tokens", "cache_write_tokens"}   per model call
    {"type": "turn_end", "turn_usd", "session_usd", "budget_usd", "stopped": reason or null}
    {"type": "notice", "text": ...}
    {"type": "error", "text": ...}
Costs are the engine's own (ResultMessage.total_cost_usd, a running total for the session): turn_usd is its change."""
from __future__ import annotations

import asyncio
import json
import sys
import threading
import time
from pathlib import Path

from claude_agent_sdk import (AssistantMessage, ClaudeSDKClient, PermissionResultAllow, PermissionResultDeny, ResultMessage,
                              TextBlock, ToolUseBlock)

from . import __version__, credentials, pipeline
from .check import check_key
from .paths import Layout

FIGURES = (".png", ".svg", ".jpg", ".jpeg")


class Channel:
    """Line-delimited JSON on stdout (locked) and an asyncio queue fed from stdin by a reader thread."""

    def __init__(self, loop: asyncio.AbstractEventLoop):
        self.loop, self.queue, self.lock = loop, asyncio.Queue(), threading.Lock()
        threading.Thread(target=self._read, daemon=True).start()

    def _read(self) -> None:
        for line in sys.stdin:
            line = line.strip()
            if not line:
                continue
            try:
                item = json.loads(line)
            except ValueError:
                continue
            self.loop.call_soon_threadsafe(self.queue.put_nowait, item)
        self.loop.call_soon_threadsafe(self.queue.put_nowait, {"type": "eof"})

    def send(self, **item) -> None:
        with self.lock:
            sys.stdout.write(json.dumps(item) + "\n")
            sys.stdout.flush()


class Session:
    def __init__(self, lay: Layout, args, channel: Channel):
        self.lay, self.args, self.channel = lay, args, channel
        self.permissions: dict[int, asyncio.Future] = {}
        self.inbox: asyncio.Queue = asyncio.Queue()
        self.next_id, self.session_usd, self.seen = 0, 0.0, {}

    async def ask(self, question: str) -> bool:
        """Permission for a tool call or a confirmation, answered in the window."""
        self.next_id += 1
        future = asyncio.get_running_loop().create_future()
        self.permissions[self.next_id] = future
        tool, _, detail = question.partition(": ")
        self.channel.send(type="permission", id=self.next_id, tool=tool, detail=detail or question)
        return await future

    def figures(self, since: float) -> None:
        """Announce figures written in the workspace since `since` (each once)."""
        for path in self.lay.workspace.rglob("*"):
            if path.suffix.lower() in FIGURES and path.is_file():
                stamp = path.stat().st_mtime
                if stamp >= since and self.seen.get(str(path)) != stamp:
                    self.seen[str(path)] = stamp
                    self.channel.send(type="image", path=str(path))

    async def pump(self) -> None:
        """Route stdin: permission replies resolve their futures, everything else goes to the inbox."""
        while True:
            item = await self.channel.queue.get()
            if item.get("type") == "permission_reply":
                future = self.permissions.pop(int(item.get("id", -1)), None)
                if future and not future.done():
                    future.set_result(bool(item.get("allow")))
                continue
            await self.inbox.put(item)
            if item.get("type") == "eof":
                return

    async def turn(self, client: ClaudeSDKClient, text: str) -> None:
        started = time.time() - 1
        await client.query(text)
        stopped = None
        async for message in client.receive_response():
            if isinstance(message, AssistantMessage):
                for block in message.content:
                    if isinstance(block, TextBlock) and block.text.strip():
                        self.channel.send(type="text", text=block.text)
                    elif isinstance(block, ToolUseBlock):
                        detail = block.input.get("command") or block.input.get("file_path") or block.input.get("job") or ""
                        self.channel.send(type="tool", name=block.name.replace("mcp__dynsyslab_agent__", "").replace("mcp__dynsyslab__", ""),
                                          detail=str(detail)[:300])
                u = message.usage or {}
                if u:
                    self.channel.send(type="usage", input_tokens=u.get("input_tokens", 0), output_tokens=u.get("output_tokens", 0),
                                      cache_read_tokens=u.get("cache_read_input_tokens", 0),
                                      cache_write_tokens=u.get("cache_creation_input_tokens", 0))
                self.figures(started)
            elif isinstance(message, ResultMessage):
                self.figures(started)
                total = message.total_cost_usd if message.total_cost_usd is not None else self.session_usd
                turn = max(0.0, total - self.session_usd)
                self.session_usd = total
                if message.is_error:
                    detail = " ".join(message.errors or []) + " " + (message.result or "")
                    low = detail.lower()
                    stopped = ("budget" if message.subtype == "error_max_budget_usd"
                               else "credits" if any(w in low for w in ("credit balance", "usage limits", "billing")) or message.api_error_status == 402
                               else "key" if "not scoped to a workspace" in low or "api key" in low or message.api_error_status in (401, 403)
                               else "error")
                    self.channel.send(type="error", text=detail.strip()[:600] or message.subtype)
                self.channel.send(type="turn_end", turn_usd=turn, session_usd=self.session_usd, budget_usd=self.args.budget_usd, stopped=stopped)


async def serve(lay: Layout, args) -> int:
    from .app import options   # the same agent as the terminal one: tools, guardrails, prompt
    channel = Channel(asyncio.get_running_loop())
    session = Session(lay, args, channel)
    pump = asyncio.create_task(session.pump())
    ok, detail = pipeline.verify_core(lay)
    latest = await asyncio.to_thread(pipeline.latest_release)
    if pipeline.update_available(lay, latest):
        channel.send(type="notice", text=f"Pipeline {latest['version']} is available (installed {pipeline.installed_version(lay)}). Ask me to update it.")
    key, workspace = credentials.api_key(interactive=False), args.console_workspace or credentials.workspace_id()
    while True:   # a usable key, from the store or from the window
        status = check_key(key, args.model, workspace, quiet=True) if key else 2
        if status == 0:
            break
        channel.send(type="setup", reason="no key yet" if not key else "needs a workspace ID" if status == 6 else "the API refused the key")
        while True:
            item = await session.inbox.get()
            if item.get("type") == "eof":
                return 0
            if item.get("type") == "set_key":
                break
        key = (item.get("key") or "").strip() or key
        workspace = (item.get("workspace") or "").strip() or workspace
        if item.get("save") and credentials.keyring is not None and key:
            credentials.keyring.set_password(credentials.SERVICE, credentials.ACCOUNT, key)
            if workspace:
                credentials.keyring.set_password(credentials.SERVICE, credentials.WORKSPACE, workspace)
    args.console_workspace = workspace
    channel.send(type="ready", version=__version__, pipeline=pipeline.installed_version(lay), verified=ok, model=args.model,
                 workspace=str(lay.workspace), budget_usd=args.budget_usd)
    async with ClaudeSDKClient(options(lay, key, args, ask=session.ask, serve=channel)) as client:
        while True:
            item = await session.inbox.get()
            kind = item.get("type")
            if kind == "eof":
                break
            if kind == "interrupt":
                await client.interrupt()
                continue
            if kind == "message" and (item.get("text") or "").strip():
                try:
                    await session.turn(client, item["text"])
                except Exception as error:   # keep the session alive; report
                    channel.send(type="error", text=str(error)[:600])
                    channel.send(type="turn_end", turn_usd=0.0, session_usd=session.session_usd, budget_usd=args.budget_usd, stopped="error")
    pump.cancel()
    return 0
