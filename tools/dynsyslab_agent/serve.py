"""`DynSysLabAgent --serve`: the agent behind a chat window (the DynSysLab workbench's Assistant), one JSON object per line.

Window -> agent (stdin)
    {"type": "message", "text": ...}                     a request
    {"type": "permission_reply", "id": n, "allow": b}    the answer to a permission request
    {"type": "set_key", "key": ..., "workspace": ..., "save": b}   the user's API key (never stored by the window)
    {"type": "interrupt"}                                stop the current answer
    {"type": "settings", "model", "effort", "budget_usd", "credits_usd", "auto"}   any subset; applied before the next request
    {"type": "new_session"}                              start a new conversation and transcript
Agent -> window (stdout)
    {"type": "ready", "version", "pipeline", "verified", "model", "workspace", "budget_usd"}
    {"type": "settings", "model", "effort", "budget_usd", "credits_usd", "auto", "total_usd", "session_usd", "transcripts"}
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
import os
import subprocess
import sys
import threading
import time
from pathlib import Path

from claude_agent_sdk import (AssistantMessage, ClaudeSDKClient, PermissionResultAllow, PermissionResultDeny, ResultMessage,
                              TextBlock, ToolUseBlock)

from . import __version__, credentials, pipeline
from .check import check_key
from .paths import Layout, owner

FIGURES = (".png", ".svg", ".jpg", ".jpeg")
SETTINGS = ("model", "effort", "budget_usd", "credits_usd", "auto", "month_limit_usd", "admin")


def state_file() -> Path:
    return Path(os.environ.get("LOCALAPPDATA", str(Path.home()))) / "DynSysLab" / "agent" / "assistant-settings.json"


def load_state() -> dict:
    try:
        return json.loads(state_file().read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def snapshot(workspace: Path, message: str) -> None:
    """The workspace has its own history (git), apart from the pipeline's releases: every request's changes are committed."""
    def git(*args):
        return subprocess.run(["git", "-C", str(workspace), "-c", "user.name=DynSysLab Agent", "-c", "user.email=agent@localhost", *args],
                              capture_output=True, stdin=subprocess.DEVNULL, creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
    try:
        if not (workspace / ".git").exists():
            ignore = workspace / ".gitignore"
            if not ignore.exists():
                ignore.write_text(".venv/\n__pycache__/\n*.npz\n*.dll\n*.exe\n*.obj\n*.pdb\n", encoding="utf-8")
            git("init", "-q")
        git("add", "-A")
        git("commit", "-q", "-m", message[:72] or "request")
    except OSError:
        pass   # no git on this machine: no history, the files themselves are untouched


class Transcript:
    """Every session is written as it happens: <workspace>/transcripts/<time>.md (to read) and .jsonl (complete)."""

    def __init__(self, folder: Path):
        folder.mkdir(parents=True, exist_ok=True)
        stem = folder / time.strftime("%Y%m%d-%H%M%S")
        self.markdown, self.lines = stem.with_suffix(".md"), stem.with_suffix(".jsonl")

    def add(self, item: dict) -> None:
        kind = item.get("type")
        if kind not in ("user", "text", "tool", "image", "error", "turn_end", "notice"):
            return
        with open(self.lines, "a", encoding="utf-8") as f:
            f.write(json.dumps({"time": time.strftime("%Y-%m-%dT%H:%M:%S"), **item}) + "\n")
        text = {"user": lambda: f"\n## You\n\n{item['text']}\n", "text": lambda: f"\n{item['text']}\n",
                "tool": lambda: f"- `{item['name']}` {item.get('detail', '')}\n", "image": lambda: f"\n![figure]({item['path']})\n",
                "error": lambda: f"\n**Error:** {item['text']}\n", "notice": lambda: f"\n_{item['text']}_\n",
                "turn_end": lambda: f"\n_request ${item.get('turn_usd', 0):.4f}, session ${item.get('session_usd', 0):.4f}_\n"}[kind]()
        with open(self.markdown, "a", encoding="utf-8") as f:
            f.write(text)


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

    transcript: Transcript | None = None

    def send(self, **item) -> None:
        with self.lock:
            if self.transcript:
                self.transcript.add(item)
            sys.stdout.write(json.dumps(item) + "\n")
            sys.stdout.flush()


class Session:
    def __init__(self, lay: Layout, args, channel: Channel):
        self.lay, self.args, self.channel = lay, args, channel
        self.permissions: dict[int, asyncio.Future] = {}
        self.inbox: asyncio.Queue = asyncio.Queue()
        self.next_id, self.session_usd, self.seen = 0, 0.0, {}
        self.client, self.session_id, self.engine_usd, self.rebuilt, self.dirty = None, None, 0.0, False, False
        self.reader, self.active, self.after, self.started, self.request = None, False, None, time.time(), ""
        self.state = load_state()
        for name in ("model", "effort", "budget_usd", "auto"):
            if name in self.state:
                setattr(args, name, self.state[name])
        args.auto = bool(getattr(args, "auto", False))
        args.admin = bool(self.state.get("admin", False))
        if "months" not in self.state:
            self.state["months"] = {time.strftime("%Y-%m"): self.state.get("total_usd", 0.0)}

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
            if path.suffix.lower() in FIGURES and path.is_file() and not {".venv", "site-packages", "pasted"} & set(path.parts):
                stamp = path.stat().st_mtime
                if stamp >= since and self.seen.get(str(path)) != stamp:
                    self.seen[str(path)] = stamp
                    self.channel.send(type="image", path=str(path))

    def save(self) -> None:
        self.state.update({n: getattr(self.args, n) for n in ("model", "effort", "budget_usd", "auto", "admin")})
        state_file().parent.mkdir(parents=True, exist_ok=True)
        state_file().write_text(json.dumps(self.state, indent=1), encoding="utf-8")

    def announce(self) -> None:
        self.channel.send(type="settings", model=self.args.model, effort=self.args.effort, budget_usd=self.args.budget_usd,
                          credits_usd=self.state.get("credits_usd", 0.0), auto=self.args.auto,
                          total_usd=self.state.get("total_usd", 0.0), session_usd=self.session_usd,
                          transcripts=str(self.lay.workspace / "transcripts"),
                          month_usd=self.state["months"].get(time.strftime("%Y-%m"), 0.0),
                          month_limit_usd=self.state.get("month_limit_usd", 0.0),
                          remaining_usd=max(0.0, self.state.get("credits_usd", 0.0) - self.state.get("total_usd", 0.0)
                                            + self.state.get("credits_mark", 0.0)),
                          admin=self.args.admin, admin_available=bool(owner().get("repository")),
                          history=[{"id": s["id"], "title": s["title"], "date": s["date"]} for s in self.state.get("history", [])])

    def configure(self, item: dict) -> None:
        for name in SETTINGS:
            if name not in item:
                continue
            value = item[name]
            if name == "credits_usd":   # the balance on the Console now; later spending here counts against it
                value = max(0.0, float(value))
                if abs(value - self.state.get(name, 0.0)) > 0.004:
                    self.state[name], self.state["credits_mark"] = value, self.state.get("total_usd", 0.0)
            elif name == "month_limit_usd":
                self.state[name] = max(0.0, float(value))
            elif name == "admin":
                if bool(value) != self.args.admin:   # another working folder: a new conversation
                    self.args.admin, self.dirty = bool(value), True
                    self.session_id, self.session_usd, self.engine_usd = None, 0.0, 0.0
            elif getattr(self.args, name) != value and (name != "budget_usd" or float(value) > 0):
                setattr(self.args, name, value)
                self.dirty = True   # a new engine, resuming the conversation, before the next request
        self.save()
        self.announce()

    async def pump(self) -> None:
        """Route stdin: permission replies resolve their futures, everything else goes to the inbox."""
        while True:
            item = await self.channel.queue.get()
            if item.get("type") == "permission_reply":
                future = self.permissions.pop(int(item.get("id", -1)), None)
                if future and not future.done():
                    future.set_result(bool(item.get("allow")))
                continue
            if item.get("type") == "interrupt":   # now, not after the turn it is meant to stop
                if self.client:
                    await self.client.interrupt()
                continue
            await self.inbox.put(item)
            if item.get("type") == "eof":
                return

    async def read(self, client: ClaudeSDKClient) -> None:
        """Read everything the engine produces, for as long as it is connected. The engine can answer again after a turn has
        ended (a background command finishing starts a turn of its own); a reader that stops at the first end of turn leaves
        that answer queued, to appear only after the user's next message."""
        try:
            async for message in client.receive_messages():
                self.receive(message)
        except asyncio.CancelledError:
            raise
        except Exception as error:   # keep the session alive; the next request starts a new engine
            self.dirty = True
            self.channel.send(type="error", text=str(error)[:600])
            self.channel.send(type="turn_end", turn_usd=0.0, session_usd=self.session_usd, budget_usd=self.args.budget_usd, stopped="error")
        finally:
            self.active = False

    def receive(self, message) -> None:
        started, text, stopped = self.started, self.request, None
        if isinstance(message, AssistantMessage):
            self.active = True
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
            total = message.total_cost_usd or 0.0
            if message.total_cost_usd is None:
                turn = 0.0
            else:   # a resumed engine may report from zero or carry the earlier total
                base = self.engine_usd if not self.rebuilt or total >= self.engine_usd else 0.0
                turn = max(0.0, total - base)
                self.engine_usd, self.rebuilt = total, False
            self.session_usd += turn
            self.session_id = message.session_id or self.session_id
            self.state["total_usd"] = self.state.get("total_usd", 0.0) + turn
            month = time.strftime("%Y-%m")
            self.state["months"][month] = self.state["months"].get(month, 0.0) + turn
            if self.session_id:
                entry = next((s for s in self.state.get("history", []) if s["id"] == self.session_id),
                             {"id": self.session_id, "title": text.strip().splitlines()[0][:60], "date": time.strftime("%m-%d %H:%M")})
                entry["usd"], entry["admin"] = self.session_usd, self.args.admin
                self.state["history"] = [entry] + [s for s in self.state.get("history", []) if s["id"] != self.session_id][:19]
            self.save()
            if message.is_error:
                detail = " ".join(message.errors or []) + " " + (message.result or "")
                low = detail.lower()
                stopped = ("budget" if message.subtype == "error_max_budget_usd"
                           else "credits" if any(w in low for w in ("credit balance", "usage limits", "billing")) or message.api_error_status == 402
                           else "key" if "not scoped to a workspace" in low or "api key" in low or message.api_error_status in (401, 403)
                           else "error")
                self.channel.send(type="error", text=detail.strip()[:600] or message.subtype)
            self.channel.send(type="turn_end", turn_usd=turn, session_usd=self.session_usd, budget_usd=self.args.budget_usd, stopped=stopped)
            self.announce()
            self.active = False
            self.after = asyncio.create_task(self.after_turn(text))

    async def submit(self, client: ClaudeSDKClient, text: str) -> None:
        """Give the engine a request now. While it is working it takes the request up between its steps."""
        if not self.active:
            self.started = time.time() - 1
        self.request, self.active = text, True
        self.channel.transcript.add({"type": "user", "text": text})
        await client.query(text)

    async def after_turn(self, request: str) -> None:
        await asyncio.to_thread(snapshot, self.lay.workspace, (request.strip().splitlines() or ["request"])[0])
        try:
            use = await self.client.get_context_usage()
            self.channel.send(type="context", percent=use.get("percentage", 0), tokens=use.get("totalTokens", 0),
                              max=use.get("maxTokens", 0))
        except Exception:
            pass


async def close(session: Session) -> None:
    if session.reader is not None:
        session.reader.cancel()
        session.reader = None
    if session.client is not None:
        client, session.client = session.client, None
        await client.disconnect()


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
    channel.transcript = Transcript(lay.workspace / "transcripts")
    channel.send(type="ready", version=__version__, pipeline=pipeline.installed_version(lay), verified=ok, model=args.model,
                 workspace=str(lay.workspace), budget_usd=args.budget_usd)
    session.announce()
    try:
        while True:
            item = await session.inbox.get()
            kind = item.get("type")
            if kind == "eof":
                break
            if kind == "settings":
                session.configure(item)
            elif kind == "resume":
                entry = next((s for s in session.state.get("history", []) if s["id"] == item.get("id")), None)
                if entry:
                    await close(session)
                    session.session_id, session.session_usd, session.engine_usd = entry["id"], entry.get("usd", 0.0), entry.get("usd", 0.0)
                    session.rebuilt, args.admin = True, bool(entry.get("admin"))
                    channel.send(type="notice", text=f"Resuming \u201c{entry['title']}\u201d. Your next message continues that conversation.")
                    session.announce()
            elif kind == "new_session":
                await close(session)
                session.session_id, session.session_usd, session.engine_usd, session.rebuilt = None, 0.0, 0.0, False
                channel.transcript = Transcript(lay.workspace / "transcripts")
                session.announce()
            elif kind == "message" and (item.get("text") or "").strip():
                limit = session.state.get("month_limit_usd", 0.0)
                month = session.state["months"].get(time.strftime("%Y-%m"), 0.0)
                remaining = args.budget_usd - session.session_usd
                if limit > 0:
                    remaining = min(remaining, limit - month)
                if remaining <= 0:
                    channel.send(type="error", text="The session cap or the monthly limit is reached. Raise Cap $ or Month $, or start a new session.")
                    channel.send(type="turn_end", turn_usd=0.0, session_usd=session.session_usd, budget_usd=args.budget_usd, stopped="budget")
                    continue
                try:
                    if session.client is None or (session.dirty and not session.active):
                        await close(session)
                        opts = options(lay, key, args, ask=session.ask, serve=channel)
                        opts.max_budget_usd, opts.resume = remaining, session.session_id
                        client = ClaudeSDKClient(opts)
                        await client.connect()
                        session.reader = asyncio.create_task(session.read(client))
                        session.client, session.dirty, session.rebuilt = client, False, session.session_id is not None
                        if session.session_id is None:
                            session.engine_usd = 0.0
                    await session.submit(session.client, item["text"])
                except Exception as error:   # keep the session alive; report
                    session.dirty = True
                    channel.send(type="error", text=str(error)[:600])
                    channel.send(type="turn_end", turn_usd=0.0, session_usd=session.session_usd, budget_usd=args.budget_usd, stopped="error")
    finally:
        await close(session)
    pump.cancel()
    return 0
