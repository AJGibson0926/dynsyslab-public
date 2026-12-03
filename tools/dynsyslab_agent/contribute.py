"""Proposing a workspace tool for the main pipeline: a pull request to the public repository, adding the tool under
contrib/<name>/. Nothing is sent before the user has seen the file list and confirmed. The maintainer reviews it;
accepting means porting it into the pipeline and releasing it, after which every agent sees it as a pipeline update.

Uses the GitHub CLI (gh) when it is installed and signed in; otherwise it writes a ZIP and the URL of a prefilled
GitHub issue for the user to attach it to."""
from __future__ import annotations

import datetime as dt
import hashlib
import json
import shutil
import subprocess
import tempfile
import urllib.parse
import zipfile
from pathlib import Path

from .extensions import tool_dir
from .paths import PUBLIC_REPOSITORY, Layout

SKIP_DIRS = {"build", "bin", ".vs", "out", "__pycache__"}
SKIP_SUFFIXES = {".dll", ".exe", ".lib", ".pdb", ".obj", ".npz", ".npy", ".zip", ".ilk", ".exp"}
MAX_BYTES = 2_000_000


def collect(lay: Layout, name: str) -> tuple[list[Path], list[str]]:
    """Files to submit and the problems that block submission."""
    root = tool_dir(lay, name)
    problems, files, total = [], [], 0
    if not root.is_dir():
        return [], [f"No tool named {name} in {lay.workspace / 'tools'}."]
    for path in sorted(root.rglob("*")):
        rel = path.relative_to(root)
        if path.is_dir() or set(rel.parts) & SKIP_DIRS or path.suffix.lower() in SKIP_SUFFIXES:
            continue
        files.append(path)
        total += path.stat().st_size
    readme = root / "README.md"
    text = readme.read_text(encoding="utf-8", errors="replace") if readme.exists() else ""
    if not text:
        problems.append("README.md is missing.")
    elif "What it does, in two or three sentences." in text or "Cite the paper behind every algorithm here" in text:
        problems.append("README.md still has template text: describe the tool and cite its references.")
    if not (root / "example.job.json").exists():
        problems.append("example.job.json is missing: add a job that shows the tool in use.")
    if total > MAX_BYTES:
        problems.append(f"The source is {total / 1e6:.1f} MB; contributions are source only, at most 2 MB.")
    return files, problems


def manifest(lay: Layout, name: str, files: list[Path], title: str, summary: str, pipeline_version: str | None) -> dict:
    root = tool_dir(lay, name)
    return {"schema": "dynsyslab.contribution/v1", "name": name, "title": title, "summary": summary,
            "pipeline_version": pipeline_version, "created": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
            "files": {f.relative_to(root).as_posix(): hashlib.sha256(f.read_bytes()).hexdigest() for f in files}}


def _run(args: list[str], cwd: Path | None = None) -> subprocess.CompletedProcess:
    return subprocess.run(args, capture_output=True, text=True, cwd=cwd)


def gh_login() -> str | None:
    if not shutil.which("gh"):
        return None
    result = _run(["gh", "api", "user", "--jq", ".login"])
    return result.stdout.strip() or None if result.returncode == 0 else None


def submit(lay: Layout, name: str, title: str, summary: str, info: dict, repo: str = PUBLIC_REPOSITORY) -> dict:
    """Open the pull request (or prepare the ZIP fallback). Call only after the user confirmed."""
    files, problems = collect(lay, name)
    if problems:
        return {"ok": False, "detail": "; ".join(problems)}
    root, stamp = tool_dir(lay, name), dt.datetime.now().strftime("%Y%m%d-%H%M")
    record_path = lay.workspace / "contributions" / f"{name}.json"
    body = (f"{summary}\n\nSubmitted with the DynSysLab Agent against pipeline {info.get('pipeline_version')}.\n\n"
            f"Files ({len(files)}) are under `contrib/{name}/`; `contribution.json` lists their SHA-256.\n\n"
            "Maintainer: accept by porting into the pipeline and releasing, or close with a reason.")
    login = gh_login()
    if not login:
        archive = lay.workspace / "contributions" / f"{name}-{stamp}.zip"
        with zipfile.ZipFile(archive, "w", zipfile.ZIP_DEFLATED) as zf:
            for f in files:
                zf.write(f, f"{name}/{f.relative_to(root).as_posix()}")
            zf.writestr(f"{name}/contribution.json", json.dumps(info, indent=1))
        url = f"https://github.com/{repo}/issues/new?" + urllib.parse.urlencode(
            {"title": f"Contribution: {title}", "labels": "contribution", "body": body + "\n\n(Attach the ZIP here.)"})
        record = {"name": name, "title": title, "submitted": stamp, "kind": "issue", "zip": str(archive), "url": url}
        record_path.write_text(json.dumps(record, indent=1), encoding="utf-8")
        return {"ok": True, "detail": f"GitHub CLI not signed in. Open {url} and attach {archive}.", "record": record}

    owner = repo.split("/")[0]
    head_repo = repo
    if login.lower() != owner.lower():
        fork = _run(["gh", "repo", "fork", repo, "--clone=false"])
        if fork.returncode != 0 and "already exists" not in (fork.stderr + fork.stdout):
            return {"ok": False, "detail": "Could not fork the repository: " + fork.stderr[-500:]}
        head_repo = f"{login}/{repo.split('/')[1]}"
    branch = f"contrib/{name}-{stamp}"
    work = Path(tempfile.mkdtemp(prefix="dynsyslab-contrib-"))
    clone = _run(["gh", "repo", "clone", head_repo, str(work / "repo"), "--", "--depth", "1"])
    if clone.returncode != 0:
        return {"ok": False, "detail": "Could not clone " + head_repo + ": " + clone.stderr[-500:]}
    repo_dir = work / "repo"
    target = repo_dir / "contrib" / name
    for f in files:
        dest = target / f.relative_to(root)
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(f, dest)
    (target / "contribution.json").write_text(json.dumps(info, indent=1), encoding="utf-8")
    for step in (["git", "checkout", "-b", branch], ["git", "add", f"contrib/{name}"],
                 ["git", "commit", "-m", f"Contribution: {title}", "-m", summary],
                 ["git", "push", "-u", "origin", branch]):
        result = _run(step, cwd=repo_dir)
        if result.returncode != 0:
            return {"ok": False, "detail": f"{' '.join(step[:2])} failed: {result.stderr[-500:]}"}
    head = branch if head_repo == repo else f"{login}:{branch}"
    create = ["gh", "pr", "create", "-R", repo, "--base", "main", "--head", head, "--title", f"Contribution: {title}",
              "--body", body]
    pr = _run(create + ["--label", "contribution"])
    if pr.returncode != 0:  # the label may not exist yet
        pr = _run(create)
    if pr.returncode != 0:
        return {"ok": False, "detail": "The branch was pushed but the pull request failed: " + pr.stderr[-500:]}
    url = pr.stdout.strip().splitlines()[-1]
    record = {"name": name, "title": title, "submitted": stamp, "kind": "pull_request", "url": url, "branch": branch}
    record_path.write_text(json.dumps(record, indent=1), encoding="utf-8")
    shutil.rmtree(work, ignore_errors=True)
    return {"ok": True, "detail": f"Pull request opened: {url}", "record": record}


def status(lay: Layout) -> str:
    rows = []
    for path in sorted((lay.workspace / "contributions").glob("*.json")):
        record = json.loads(path.read_text(encoding="utf-8"))
        state = "submitted as an issue; check it on GitHub" if record.get("kind") == "issue" else "unknown"
        if record.get("kind") == "pull_request" and shutil.which("gh"):
            view = _run(["gh", "pr", "view", record["url"], "--json", "state,labels,closedAt,mergedAt,comments"])
            if view.returncode == 0:
                data = json.loads(view.stdout)
                labels = {label["name"] for label in data.get("labels", [])}
                last = (data.get("comments") or [{}])[-1].get("body", "")[:300]
                if data["state"] == "OPEN":
                    state = "under review"
                elif data["state"] == "MERGED" or "accepted" in labels:
                    state = "accepted: it reaches you as a pipeline update once released"
                else:
                    state = "declined" + (f": {last}" if last else "")
        rows.append(f"{record['name']} ({record['submitted']}): {state}  {record.get('url', '')}")
    return "\n".join(rows) or "No contributions submitted yet."
