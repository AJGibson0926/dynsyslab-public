"""Where things live: the installed pipeline (read-only to the agent), the user's data root, the agent workspace,
and the agent's own state. Nothing here writes into the installed pipeline."""
from __future__ import annotations

import json
import os
from dataclasses import dataclass
from pathlib import Path

PUBLIC_REPOSITORY = "AJGibson0926/dynsyslab-public"
LOCALAPPDATA = Path(os.environ.get("LOCALAPPDATA", Path.home() / "AppData" / "Local"))


def _runtime() -> dict:
    """The installer's runtime.json (install root, project root, archive root), if present."""
    path = LOCALAPPDATA / "DynSysLab" / "runtime.json"
    try:
        return json.loads(path.read_text(encoding="utf-8-sig"))
    except (OSError, ValueError):
        return {}


@dataclass(frozen=True)
class Layout:
    install: Path      # the verified release: bin, include, lib, resources (never written by the agent)
    data: Path         # the user's DynSysLab folder (archives live here)
    workspace: Path    # everything the agent may write: tools, jobs, scripts, notes, contributions
    archives: Path     # archive root passed to every job
    state: Path        # the agent's own files: integrity manifest, settings

    @property
    def cli(self) -> Path:
        return self.install / "bin" / "dynsyslab-cli.exe"

    @property
    def viewer_cli(self) -> Path:
        return self.install / "bin" / "DynSysLabViewerCli.exe"

    @property
    def sdk_example(self) -> Path:
        """The extension SDK's example project shipped with the release."""
        for candidate in (self.install / "resources" / "sdk" / "examples" / "native-extension",
                          self.install / "resources" / "examples" / "native-extension"):
            if candidate.is_dir():
                return candidate
        return self.install / "resources" / "sdk" / "examples" / "native-extension"

    def ensure(self) -> "Layout":
        for folder in (self.workspace / "tools", self.workspace / "jobs", self.workspace / "scripts",
                       self.workspace / "notes", self.workspace / "contributions", self.archives, self.state):
            folder.mkdir(parents=True, exist_ok=True)
        readme = self.workspace / "README.md"
        if not readme.exists():
            readme.write_text(WORKSPACE_README, encoding="utf-8")
        return self


def owner() -> dict:
    """The maintainer's own folders, from <agent state>\\admin.json: {"repository": ..., "claude_project": ...}. The file is
    written by hand on that machine only; without it there is no admin mode."""
    try:
        data = json.loads((LOCALAPPDATA / "DynSysLab" / "agent" / "admin.json").read_text(encoding="utf-8-sig"))
    except (OSError, ValueError):
        return {}
    return {k: v for k, v in data.items() if k in ("repository", "claude_project") and Path(v).is_dir()}


def layout(install: str | None = None, data: str | None = None, workspace: str | None = None) -> Layout:
    runtime = _runtime()
    install_root = Path(install or os.environ.get("DYNSYSLAB_INSTALL") or runtime.get("install_root")
                        or LOCALAPPDATA / "Programs" / "DynSysLab")
    data_root = Path(data or runtime.get("project_root") or Path.home() / "Documents" / "DynSysLab")
    archives = data_root / "archives" if data else Path(runtime.get("archive_root") or data_root / "archives")
    work = Path(workspace or data_root / "agent-workspace")
    return Layout(install=install_root.resolve(), data=data_root.resolve(), workspace=work.resolve(),
                  archives=archives.resolve(), state=(LOCALAPPDATA / "DynSysLab" / "agent").resolve())


WORKSPACE_README = """# DynSysLab Agent workspace

Everything the DynSysLab Agent writes lives here. The installed pipeline is never changed.

- `tools/<name>/`: your own pipeline tools, each a native extension (one DLL built against the installed SDK).
  Jobs use one by listing its DLL in `"extensions"`. Each tool keeps a README with what it does, its references,
  and an example job.
- `jobs/`: compute jobs (JSON) the agent wrote and ran.
- `scripts/`: analysis and plotting scripts. They read archives; jobs cannot call them.
- `notes/`: reports and notes.
- `contributions/`: what you submitted for review, and its status.

None of this is uploaded anywhere unless you submit a contribution and confirm it.
"""
