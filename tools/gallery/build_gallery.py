"""Build the Viewer's teaching gallery through the pipeline.

Each file of resources/teaching-gallery/ holds gallery entries (specifications). Every entry is sent to
the native CLI as an analytic query (operation "teaching_entry"); the returned Viewer documents and an
index are written under <archive root>/teaching-gallery/, where the Viewer lists them.

    py -3.12 tools/gallery/build_gallery.py --cli PATH/dynsyslab-cli.exe --out FOLDER [--only KEY ...]

docs/architecture/TEACHING_GALLERY.md documents the entry format and the figure generators.
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SPECS = ROOT / "resources" / "teaching-gallery"
BELOW_NORMAL = getattr(subprocess, "BELOW_NORMAL_PRIORITY_CLASS", 0)


def entries():
    """All entries, with the group and its order taken from the file that holds them."""
    seen: dict[str, str] = {}
    for path in sorted(SPECS.glob("*.json")):
        document = json.loads(path.read_text(encoding="utf-8"))
        for order, entry in enumerate(document["entries"]):
            entry.setdefault("group", document["group"])
            entry.setdefault("order", order)
            entry["group_order"] = document.get("group_order", 0)
            if entry["key"] in seen:
                raise SystemExit(f"duplicate key {entry['key']} in {path.name} and {seen[entry['key']]}")
            seen[entry["key"]] = path.name
            yield entry


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--cli", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--only", nargs="*", default=None)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    index, failed = [], []
    with tempfile.TemporaryDirectory() as scratch:
        query = Path(scratch) / "query.json"
        for entry in entries():
            target = args.out / f"{entry['key']}.json"
            row = {k: entry[k] for k in ("key", "title", "group", "order", "group_order")}
            row["file"] = target.name
            if args.only is None or entry["key"] in args.only:
                query.write_text(json.dumps({"schema": "dynsyslab.analytic-query/v1",
                                             "operation": "teaching_entry", "entry": entry}), encoding="utf-8")
                run = subprocess.run([str(args.cli), "analytic", str(query)], capture_output=True,
                                     creationflags=BELOW_NORMAL)
                if run.returncode:
                    failed.append((entry["key"], (run.stderr or run.stdout).decode("utf-8", "replace")[-400:]))
                    continue
                target.write_bytes(run.stdout)
            if target.is_file():
                index.append(row)
    (args.out / "index.json").write_text(
        json.dumps({"schema": "dynsyslab.teaching-gallery/v1", "entries": index}, indent=1), encoding="utf-8")
    for key, message in failed:
        print(f"FAILED {key}: {message}", file=sys.stderr)
    print(f"{len(index)} entries in {args.out}; {len(failed)} failed")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
