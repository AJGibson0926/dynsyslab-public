"""Python 3.10 is the oldest version the public checks run. Lists f-strings that only parse from 3.12 on (PEP 701): the string's own
quote, a backslash or a comment inside a replacement field. Needs Python 3.12 itself; exit code 1 when it finds one."""
import io
import subprocess
import sys
import tokenize


def too_new(text: str) -> list[tuple[int, str]]:
    """The lines of a source text with such an f-string, and what is too new about each."""
    found, quotes = [], []
    for token in tokenize.generate_tokens(io.StringIO(text).readline):
        kind = tokenize.tok_name[token.type]
        quote = token.string.lstrip("rRfFbBuU")
        if kind == "FSTRING_START":
            if quotes and quotes[-1] == quote:
                found.append((token.start[0], "nested quote"))
            quotes.append(quote)
        elif kind == "FSTRING_END":
            quotes.pop()
        elif quotes and kind == "STRING" and len(quotes[-1]) == 1 and quote.startswith(quotes[-1]):
            found.append((token.start[0], "same quote"))
        elif quotes and kind != "FSTRING_MIDDLE" and "\\" in token.string:
            found.append((token.start[0], "backslash"))
        elif quotes and kind == "COMMENT":
            found.append((token.start[0], "comment"))
    return found


if __name__ == "__main__":
    problems = 0
    for path in subprocess.run(["git", "ls-files", "*.py"], capture_output=True, text=True, check=True).stdout.split():
        with open(path, encoding="utf-8-sig") as source:
            for line, what in too_new(source.read()):
                print(f"{path}:{line}: {what} inside an f-string needs Python 3.12")
                problems += 1
    sys.exit(1 if problems else 0)
