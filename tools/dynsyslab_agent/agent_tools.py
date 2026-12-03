"""The agent's own tools (an in-process MCP server): pipeline status and updates, workspace tools, contributions.
DynSysLab's computations come from the pipeline's own MCP server (`dynsyslab-cli mcp`), not from here."""
from __future__ import annotations

import asyncio
from pathlib import Path
from typing import Annotated

from claude_agent_sdk import create_sdk_mcp_server, tool

from . import contribute, extensions, pipeline
from .paths import PUBLIC_REPOSITORY, Layout


def _text(text: str, error: bool = False) -> dict:
    result = {"content": [{"type": "text", "text": text}]}
    if error:
        result["is_error"] = True
    return result


def server(lay: Layout, confirm, open_viewer=None):
    """`confirm(question) -> bool` asks the user (awaitable); `open_viewer(path)` shows an archive in the Viewer (default: launch it)."""
    def show(path: str) -> None:
        if open_viewer:
            open_viewer(path)
            return
        import subprocess
        subprocess.Popen([str(lay.install / "bin" / "DynSysLabViewer.exe"), "--archive-focus", path])

    @tool("pipeline_status", "Installed pipeline version, the latest public release, and whether the installed "
          "files still match their verified release.", {})
    async def pipeline_status(args):
        latest = await asyncio.to_thread(pipeline.latest_release)
        ok, detail = await asyncio.to_thread(pipeline.verify_core, lay)
        lines = [f"installed: {pipeline.installed_version(lay)} at {lay.install}",
                 f"latest release: {latest['version'] if latest else 'unknown (offline?)'}",
                 f"integrity: {'verified' if ok else 'NOT verified'} ({detail})"]
        if pipeline.update_available(lay, latest):
            lines.append("An update is available: ask the user whether to install it (update_pipeline).")
        return _text("\n".join(lines))

    @tool("update_pipeline", "Install the latest public pipeline release (asks the user first).", {})
    async def update_pipeline(args):
        latest = await asyncio.to_thread(pipeline.latest_release)
        if not pipeline.update_available(lay, latest):
            return _text("The installed pipeline is already the latest release.")
        if not await confirm(f"Install DynSysLab {latest['version']} (now {pipeline.installed_version(lay)}) "
                             f"from github.com/{PUBLIC_REPOSITORY}?"):
            return _text("The user declined the update.")
        ok = await asyncio.to_thread(pipeline.install_release, lay, latest)
        return _text(f"Installed {latest['version']}." if ok else "The update failed; the previous install is unchanged.",
                     error=not ok)

    @tool("new_tool", "Start a new pipeline tool in workspace/tools/<name> from the installed extension SDK.",
          {"name": Annotated[str, "lowercase_with_underscores"]})
    async def new_tool(args):
        try:
            return _text(extensions.scaffold(lay, args["name"]))
        except ValueError as error:
            return _text(str(error), error=True)

    @tool("build_tool", "Build workspace/tools/<name> into an extension DLL against the installed SDK.",
          {"name": Annotated[str, "the tool's folder name"]})
    async def build_tool(args):
        try:
            ok, detail = await asyncio.to_thread(extensions.build, lay, args["name"])
        except ValueError as error:
            return _text(str(error), error=True)
        return _text(detail, error=not ok)

    @tool("list_tools", "List the user's workspace tools and their built DLLs.", {})
    async def list_tools(args):
        return _text(extensions.list_tools(lay))

    @tool("submit_contribution", "Propose a workspace tool for the main pipeline as a pull request to the public "
          "repository. Shows the user the exact files first and sends nothing unless they confirm.",
          {"name": Annotated[str, "the tool's folder name"],
           "title": Annotated[str, "one-line title"],
           "summary": Annotated[str, "what it adds, why the pipeline needs it, and the evidence"]})
    async def submit_contribution(args):
        try:
            files, problems = contribute.collect(lay, args["name"])
        except ValueError as error:
            return _text(str(error), error=True)
        if problems:
            return _text("Not ready to submit: " + " ".join(problems), error=True)
        root = extensions.tool_dir(lay, args["name"])
        listing = "\n".join("  " + f.relative_to(root).as_posix() for f in files)
        question = (f"Submit '{args['title']}' for review? These {len(files)} files become public in a pull request to "
                    f"github.com/{PUBLIC_REPOSITORY} under contrib/{args['name']}/:\n{listing}\nSend")
        if not await confirm(question):
            return _text("The user chose not to submit.")
        info = contribute.manifest(lay, args["name"], files, args["title"], args["summary"],
                                   pipeline.installed_version(lay))
        result = await asyncio.to_thread(contribute.submit, lay, args["name"], args["title"], args["summary"], info)
        return _text(result["detail"], error=not result["ok"])

    @tool("contribution_status", "Review status of the user's submitted contributions.", {})
    async def contribution_status(args):
        return _text(await asyncio.to_thread(contribute.status, lay))

    @tool("open_viewer", "Open an archive (a solution, a fit, a K-ROM, a report) in the DynSysLab Viewer for the user to explore.",
          {"path": Annotated[str, "absolute path of the archive (.npz)"]})
    async def open_viewer_tool(args):
        path = Path(args["path"]).resolve()
        if not path.is_file():
            return _text(f"{path} is not a file.", error=True)
        show(str(path))
        return _text(f"Opened {path.name} in the Viewer.")

    tools = [pipeline_status, update_pipeline, new_tool, build_tool, list_tools, submit_contribution, contribution_status, open_viewer_tool]
    return create_sdk_mcp_server("dynsyslab_agent", "1.0.0", tools), [f"mcp__dynsyslab_agent__{t.name}" for t in tools]
