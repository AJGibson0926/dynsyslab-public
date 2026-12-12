"""The pipeline backend: the public GitHub release. The agent never changes the installed pipeline itself; it asks
the release's own verified installer (install.ps1: SHA-256 checked ZIP, traversal-checked extraction) to install a
newer release, and it keeps a hash manifest of the installed files so any local change is detected before a job runs."""
from __future__ import annotations

import hashlib
import json
import re
import subprocess
import tempfile
import urllib.request
from pathlib import Path

from .paths import PUBLIC_REPOSITORY, Layout

API = "https://api.github.com/repos/{repo}/releases/latest"


def manifest_path(lay: Layout) -> Path:
    """One manifest per install folder, so another install root never inherits this one's reference."""
    tag = hashlib.sha256(str(lay.install).lower().encode()).hexdigest()[:12]
    return lay.state / f"core-manifest-{tag}.json"


def installed_version(lay: Layout) -> str | None:
    """Version recorded by install.ps1 (release-install.json), e.g. '0.11.1'."""
    try:
        info = json.loads((lay.install / "release-install.json").read_text(encoding="utf-8-sig"))
    except (OSError, ValueError):
        return None
    if info.get("version"):
        return str(info["version"])
    match = re.search(r"DynSysLab-([0-9][0-9A-Za-z.+-]*)-windows", str(info.get("package", "")))
    return match.group(1) if match else None


def _key(version: str | None) -> tuple:
    return tuple(int(p) for p in re.findall(r"\d+", version or "0")[:3])


def latest_release(repo: str = PUBLIC_REPOSITORY, timeout: float = 10.0) -> dict | None:
    """The latest public release: {'version', 'tag', 'installer_url'}; None when offline or rate-limited."""
    request = urllib.request.Request(API.format(repo=repo), headers={
        "Accept": "application/vnd.github+json", "User-Agent": "DynSysLab-agent"})
    try:
        with urllib.request.urlopen(request, timeout=timeout) as response:
            release = json.load(response)
    except (OSError, ValueError):
        return None
    tag = str(release.get("tag_name", ""))
    installer = next((a["browser_download_url"] for a in release.get("assets", []) if a.get("name") == "install.ps1"), None)
    return {"version": tag.lstrip("v"), "tag": tag, "installer_url": installer}


def update_available(lay: Layout, latest: dict | None) -> bool:
    return bool(latest and latest.get("version") and _key(latest["version"]) > _key(installed_version(lay)))


def install_release(lay: Layout, latest: dict, log=print) -> bool:
    """Run the release's own install.ps1 for that tag into the same install root. Returns True on success."""
    if not latest.get("installer_url"):
        log("This release has no install.ps1 asset; install it from the release page instead.")
        return False
    work = Path(tempfile.mkdtemp(prefix="dynsyslab-agent-update-"))
    script = work / "install.ps1"
    urllib.request.urlretrieve(latest["installer_url"], script)
    command = ["powershell", "-NoProfile", "-ExecutionPolicy", "Bypass", "-File", str(script),
               "-Version", latest["tag"], "-InstallRoot", str(lay.install), "-NoShortcuts", "-NoQuickstart", "-NoAgentSetup"]
    result = subprocess.run(command, capture_output=True, text=True)
    log((result.stdout or "").strip()[-2000:])
    if result.returncode != 0:
        log((result.stderr or "").strip()[-2000:])
        return False
    record_manifest(lay)
    return True


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _files(root: Path) -> dict[str, Path]:
    return {p.relative_to(root).as_posix(): p for p in sorted(root.rglob("*")) if p.is_file() and ".previous-" not in p.name}


def _stamp(path: Path) -> list[int]:
    s = path.stat()
    return [s.st_size, s.st_mtime_ns]


def _hash_tree(root: Path, known: dict | None = None) -> tuple[dict[str, str], dict[str, list[int]]]:
    """SHA-256 of every file, reusing a known hash where the file's size and modification time are unchanged."""
    hashes, stamps = {}, {}
    for name, path in _files(root).items():
        stamps[name] = _stamp(path)
        if known and known.get("stamps", {}).get(name) == stamps[name] and name in known.get("files", {}):
            hashes[name] = known["files"][name]
        else:
            hashes[name] = _sha256(path)
    return hashes, stamps


def record_manifest(lay: Layout) -> None:
    """Hash every installed file of a freshly verified install, so later changes can be detected."""
    lay.state.mkdir(parents=True, exist_ok=True)
    files, stamps = _hash_tree(lay.install)
    data = {"version": installed_version(lay), "install": str(lay.install), "files": files, "stamps": stamps}
    manifest_path(lay).write_text(json.dumps(data, indent=0), encoding="utf-8")


def verify_core(lay: Layout) -> tuple[bool, str]:
    """Compare the installed pipeline with the manifest recorded at install time."""
    path = manifest_path(lay)
    if not path.exists():
        return False, "no integrity manifest yet"
    saved = json.loads(path.read_text(encoding="utf-8"))
    version = installed_version(lay)
    if version and (saved.get("version") != version or saved.get("install") != str(lay.install)):
        # Another release was installed with its own checksum-verifying installer: any installed version may run jobs, and it
        # becomes the reference. Changes to the files of one and the same version are still refused.
        record_manifest(lay)
        return True, ""
    # A file whose size and modification time match the manifest keeps its recorded hash; any other file is re-hashed, so an
    # edit is still caught (a write changes the time stamp; restoring a stamp by hand is beyond what this guards against).
    now, _ = _hash_tree(lay.install, saved)
    changed = sorted(k for k in saved["files"].keys() & now.keys() if saved["files"][k] != now[k])
    added, removed = sorted(now.keys() - saved["files"].keys()), sorted(saved["files"].keys() - now.keys())
    if changed or added or removed:
        sample = (changed + added + removed)[:5]
        return False, f"{len(changed)} changed, {len(added)} added, {len(removed)} removed (e.g. {', '.join(sample)})"
    return True, f"{len(now)} files match the manifest"
