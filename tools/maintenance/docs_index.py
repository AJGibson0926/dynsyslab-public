"""Writes docs/INDEX.md, one line per document, and checks it and the links between documents.

    py -3.12 tools/maintenance/docs_index.py           # write
    py -3.12 tools/maintenance/docs_index.py --check   # fail when the index is stale or a link is broken

A document's line is its first heading and its first sentence. Links to figures and data that stay outside Git
(viewer_outputs/, archives/, a report's figures/) are not checked.
"""
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
INDEX = ROOT / "docs" / "INDEX.md"
SECTIONS = (("docs", "Start, install, operate"), ("docs/architecture", "Features and how they work"),
            ("docs/case-studies", "Case studies"), ("docs/reports", "Reports"), ("docs/notes", "Notes"),
            ("docs/architecture/native-port", "Records of the native port"), ("docs/provenance", "Provenance"))


def tracked():
    out = subprocess.run(["git", "ls-files", "-co", "--exclude-standard", "*.md"], cwd=ROOT, capture_output=True, text=True, check=True).stdout
    return [ROOT / line for line in out.split("\n") if line and (ROOT / line).exists() and not line.startswith("runs/")]


def prose(path):
    return re.sub(r"```.*?```", "", path.read_text(encoding="utf-8", errors="replace"), flags=re.S)


def describe(path):
    text = prose(path)
    heading = re.search(r"^#\s+(.+)$", text, re.M)
    title = heading.group(1).strip() if heading else path.stem.replace("_", " ").capitalize()
    for block in re.split(r"\n\s*\n", text[heading.end():] if heading else text):
        block = " ".join(block.split())
        if not block or block[0] in "#|<>!-*`$" or block.startswith(("Status", "Date")):
            continue
        block = re.sub(r"\[([^\]]+)\]\([^)]*\)", r"\1", block)
        sentence = re.split(r"(?<=[.!?:])\s", block)[0].rstrip(":")
        if "$" in sentence or len(sentence) < 20:
            return title, ""
        if len(sentence) > 180:
            sentence = sentence[:180].rsplit(" ", 1)[0] + " ..."
        return title, sentence.replace("**", "")
    return title, ""


def index(files):
    lines = ["# Index of the documentation", "",
             "Written by `tools/maintenance/docs_index.py`; do not edit by hand. New here: [Start here](START_HERE.md).", ""]
    shown = {folder for folder, _ in SECTIONS}
    groups = {}
    for path in files:
        folder = path.relative_to(ROOT).parent
        if folder.parts[:1] != ("docs",) or path == INDEX:
            continue
        while folder.as_posix() not in shown:
            folder = folder.parent
        groups.setdefault(folder.as_posix(), []).append(path)
    for folder, name in SECTIONS:
        if folder not in groups:
            continue
        lines += [f"## {name}", ""]
        for title, sentence, path in sorted((*describe(p), p) for p in groups[folder]):
            link = path.relative_to(INDEX.parent).as_posix().replace(" ", "%20")
            title = title.replace("[", "(").replace("]", ")")
            lines.append(f"- [{title}]({link})" + (f": {sentence}" if sentence else ""))
        lines.append("")
    return "\n".join(lines)


def broken(files):
    out = []
    for path in files:
        for target in re.findall(r"\]\(([^)#\s]+)(?:#[^)]*)?\)", re.sub(r"`[^`\n]*`", "", prose(path))):
            if re.match(r"[a-z]+:", target) or re.search(r"(^|/)(viewer_outputs|archives|figures)/", target):
                continue
            if not (path.parent / target.replace("%20", " ")).exists():
                out.append(f"{path.relative_to(ROOT).as_posix()}: {target}")
    return out


def main():
    files = tracked()
    text = index(files)
    if "--check" not in sys.argv:
        INDEX.write_text(text, encoding="utf-8", newline="\n")
        files = tracked()
    problems = broken(files)
    if not INDEX.exists() or INDEX.read_text(encoding="utf-8") != text:
        problems.append("docs/INDEX.md is out of date: run tools/maintenance/docs_index.py")
    print("\n".join(problems) or f"documentation index and links ok ({len(files)} documents)")
    return bool(problems)


if __name__ == "__main__":
    sys.exit(main())
