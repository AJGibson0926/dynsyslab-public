"""Turns links to documents that a public export leaves out into plain text, in the current folder's tracked Markdown files.
Used by export-public.sh on the exported tree; it never touches the private checkout's documents."""
import re
import subprocess
from pathlib import Path

LINK = re.compile(r"\[([^\]\[]+)\]\(([^)\s#:]+\.(?:md|json))(#[^)]*)?\)")


def main() -> None:
    """Rewrites each file that has such a link and says which."""
    files = subprocess.run(["git", "ls-files", "*.md"], capture_output=True, text=True, check=True).stdout.split()
    for name in files:
        path = Path(name)
        text = path.read_bytes().decode("utf-8")
        plain = LINK.sub(lambda m: m[0] if (path.parent / m[2]).exists() else m[1], text)
        if plain != text:
            path.write_bytes(plain.encode("utf-8"))
            print("links made plain:", name)


if __name__ == "__main__":
    main()
