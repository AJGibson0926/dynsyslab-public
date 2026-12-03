"""What the agent may touch. Enforced in a PreToolUse hook, which sees every tool call (built-in, MCP and subagent).

- Write, Edit, NotebookEdit: only inside the workspace.
- Read, Glob, Grep: the workspace, the data root (archives) and the installed pipeline (docs, examples, SDK).
- Shell (Bash, PowerShell): never with GitHub push/merge commands or anything that names the installed pipeline's
  folder other than running its two command-line programs; every other command is shown to the user to approve,
  unless they started the agent with --trust-shell.
- run_job: refused when the installed pipeline no longer matches its install manifest.

On Windows, Claude Code cannot sandbox shell commands at the operating-system level, so the shell rules are a
policy, not isolation. The integrity check is what guarantees that no job runs on a modified pipeline."""
from __future__ import annotations

import os
import re
from pathlib import Path

from .paths import Layout

WRITE_TOOLS = {"Write", "Edit", "MultiEdit", "NotebookEdit"}
READ_TOOLS = {"Read", "Glob", "Grep"}
SHELL_TOOLS = {"Bash", "PowerShell"}
# GitHub writes go only through submit_contribution, which shows the user what is sent and asks first.
FORBIDDEN_SHELL = [r"\bgit\s+push\b", r"\bgit\s+remote\s+(add|set-url)\b", r"\bgh\s+(pr|repo|release|api|workflow|secret|auth)\b",
                   r"\bgh\s+.*\bmerge\b", r"Set-ExecutionPolicy", r"\breg(\.exe)?\s+(add|delete)\b", r"\bschtasks\b",
                   r"\bsetx\b", r"SetEnvironmentVariable", r"ANTHROPIC_API_KEY", r"DYNSYSLAB_ANTHROPIC_KEY"]


def _norm(path: str | os.PathLike, cwd: Path) -> Path:
    candidate = Path(os.path.expandvars(os.path.expanduser(str(path))))
    if not candidate.is_absolute():
        candidate = cwd / candidate
    return Path(os.path.normcase(os.path.realpath(candidate)))


def _inside(path: Path, root: Path) -> bool:
    root = Path(os.path.normcase(os.path.realpath(root)))
    return path == root or root in path.parents


class Policy:
    def __init__(self, lay: Layout, trust_shell: bool = False):
        self.lay, self.trust_shell = lay, trust_shell
        self.writable = [lay.workspace]
        self.readable = [lay.workspace, lay.data, lay.archives, lay.install]
        self.allowed_programs = [str(lay.cli), str(lay.viewer_cli)]

    def _paths(self, tool: str, data: dict) -> list[str]:
        keys = ("file_path", "notebook_path", "path")
        found = [data[k] for k in keys if isinstance(data.get(k), str) and data.get(k)]
        if tool in ("Glob", "Grep") and not found:
            found = [str(self.lay.workspace)]  # no path: the agent's cwd, the workspace
        return found

    def check(self, tool: str, data: dict) -> tuple[str, str]:
        """Return (decision, reason): decision is 'allow', 'deny' or 'ask'."""
        cwd = self.lay.workspace
        if tool in WRITE_TOOLS:
            for p in self._paths(tool, data):
                if not any(_inside(_norm(p, cwd), r) for r in self.writable):
                    return "deny", (f"{p} is outside the workspace. The agent writes only in {self.lay.workspace}; "
                                    "the installed pipeline and everything else are read-only.")
            return "allow", "inside the workspace"
        if tool in READ_TOOLS:
            for p in self._paths(tool, data):
                if not any(_inside(_norm(p, cwd), r) for r in self.readable):
                    return "deny", f"{p} is outside the folders the agent may read (workspace, data, installed pipeline)."
            return "allow", "readable folder"
        if tool in SHELL_TOOLS:
            return self._shell(str(data.get("command", "")))
        return "allow", ""

    def _shell(self, command: str) -> tuple[str, str]:
        for pattern in FORBIDDEN_SHELL:
            if re.search(pattern, command, re.IGNORECASE):
                return "deny", ("This command is not available to the agent (GitHub writes, keys, system settings). "
                                "Use submit_contribution to propose work for the main pipeline.")
        lowered = os.path.normcase(command.replace("/", "\\"))
        install = os.path.normcase(str(self.lay.install))
        drive, rest = os.path.splitdrive(install)  # Git Bash spells C:\x as /c/x
        variants = {install, ("\\" + drive.rstrip(":") + rest) if drive else install,
                    "\\".join(Path(install).parts[-2:])}  # catches $env:LOCALAPPDATA\Programs\DynSysLab and similar
        if any(v in lowered for v in variants):
            stripped = lowered
            for program in self.allowed_programs:
                p = os.path.normcase(program)
                d, r = os.path.splitdrive(p)
                stripped = stripped.replace(p, "").replace("\\" + d.rstrip(":") + r, "")
            if any(v in stripped for v in variants):
                return "deny", ("Commands may run the pipeline's programs but must not otherwise touch the installed "
                                f"pipeline in {self.lay.install}.")
        return ("allow", "trusted shell") if self.trust_shell else ("ask", "shell command")


def pre_tool_hook(policy: Policy, integrity):
    """Build the PreToolUse hook. `integrity()` returns (ok, detail) for the installed pipeline."""

    async def hook(event, tool_use_id, context):
        tool, data = event.get("tool_name", ""), event.get("tool_input") or {}
        if tool.endswith("__run_job"):
            ok, detail = integrity()
            if not ok:
                return _decision("deny", "The installed pipeline does not match its verified release (" + detail +
                                 "). Reinstall it with /update before running jobs.")
            return {}
        decision, reason = policy.check(tool, data)
        if decision == "allow" and tool not in (WRITE_TOOLS | READ_TOOLS) and tool not in SHELL_TOOLS:
            return {}  # no opinion: other tools follow the normal permission rules
        return _decision(decision, reason)

    return hook


def _decision(decision: str, reason: str) -> dict:
    return {"hookSpecificOutput": {"hookEventName": "PreToolUse", "permissionDecision": decision,
                                   "permissionDecisionReason": reason}}
