"""The settings files and the code agree: every number the code asks job-defaults.json for is there, and none is left over.

Usage: py -3.12 tools/build/settings-check.py
"""
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def main():
    problems = []
    for path in sorted((ROOT / "resources" / "settings").rglob("*.json")):
        document = json.loads(path.read_text(encoding="utf-8"))
        if not str(document.get("schema", "")).startswith("dynsyslab."):
            problems.append(f"{path.name}: no schema")
    defaults = json.loads((ROOT / "resources" / "settings" / "job-defaults.json").read_text(encoding="utf-8"))
    there = {f"{group}.{name}" for group, entries in defaults.items() if isinstance(entries, dict) for name in entries}
    asked = set()
    for source in (ROOT / "workflow" / "native" / "src").glob("*.cpp"):
        asked.update(re.findall(r'\bjobDefault\("([^"]+)"\)', source.read_text(encoding="utf-8")))
    problems += [f"job-defaults.json lacks {name}" for name in sorted(asked - there)]
    problems += [f"job-defaults.json has {name}, which nothing reads" for name in sorted(there - asked)]
    print("\n".join(problems) or f"settings ok: {len(asked)} job defaults")
    return bool(problems)


if __name__ == "__main__":
    sys.exit(main())
