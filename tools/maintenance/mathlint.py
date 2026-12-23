"""Find LaTeX in Markdown that the Claude app shows raw, and fix the mechanical cases.

The rules are those of the app's renderer (file pane and chat), measured on its parser on 2026-12-15. They are
written out in docs/WRITING_MATH.md. In short:

1. Markdown runs first. Inside an inline span, a backslash before ASCII punctuation is an escape and disappears:
   write \\thinspace, \\medspace, \\lbrace, \\rbrace, \\Vert instead of \\, \\; \\{ \\} \\| (display math is safe).
2. Display math $$...$$ must be a paragraph of its own. Inside a paragraph or a list item's text it stays raw.
3. Each $ is paired with the next $. A span the app rejects leaves its closing $ to open the next span, so one bad span
   can leave the rest of the paragraph raw.
4. An inline span is kept only if it is a single letter, simple arithmetic not starting with a digit (x-1, a+b), or
   contains one of \\ ^ { } = < > | ! + or a subscript like x_1, with no plain word of four letters outside braces and
   commands; at most 60 characters; no space just inside a delimiter; not ending in an operator, (, { or ,.
   Rejected: $DR(g)$, $Rf$, $K(u,v)$, $2$, $1/2$, $0.4498$. Kept: $R$, $W^u$, $\\mathrm{D}R(g)$, $Rf{}$, $c=2$.
5. Conservative extras: no letter, digit, hyphen or quotation mark glued to a delimiter,
   no * inside inline math (Markdown emphasis; use \\ast), no | inside inline math in a table (use \\vert).
6. No control characters. A script that writes LaTeX through a non-raw string turns \\a, \\b, \\f, \\v into them
   (\\ast became BEL + "st").

Usage: python tools/maintenance/mathlint.py [--fix] FILE...   (exit status 1 if problems remain)
"""
import re
import sys

PUNCT = set('!"#$%&\'()*+,-./:;<=>?@[\\]^_`{|}~')
ESCAPE_FIX = {',': r'\thinspace ', ';': r'\medspace ', '!': '', '{': r'\lbrace ', '}': r'\rbrace ', '|': r'\Vert ',
              ':': r'\medspace ', ' ': r'\space ', '>': r'\medspace '}
NUM = r'-?(?:\d+(?:[.,]\d+)*[a-z]{0,2}|[a-z])[!\']*'
OP = r'(?: ?[-+*/:] ?|, )'
TERM = rf'(?:{NUM}|\({NUM}(?:{OP}{NUM})*\))'
ARITH = re.compile(rf'^{TERM}(?:(?:{OP}|(?=\()){TERM})*$', re.I)
WORD = re.compile(r'(?<![\\A-Za-z])[A-Za-z]{4}')
GLUE = set('-"“”‘‐‑')  # rule 17 of docs/WRITING_MATH.md: shown raw when glued outside a $


def outside_braces(body):
    """Body with brace contents blanked and each backslash pair kept, as the renderer tests for words."""
    out, depth, i = [], 0, 0
    while i < len(body):
        c = body[i]
        if c == '\\':
            out.append(body[i:i + 2] if depth == 0 else '  ')
            i += 2
            continue
        if c == '{':
            depth += 1
        elif c == '}' and depth > 0:
            depth -= 1
        elif depth == 0:
            out.append(c)
            i += 1
            continue
        out.append(' ')
        i += 1
    return ''.join(out)


def unbalanced(body):
    paren = brace = bars = 0
    i = 0
    while i < len(body):
        c = body[i]
        if c == '\\':
            i += 2
            continue
        if c in '([':
            paren += 1
        elif c in ')]':
            paren -= 1
            if paren < 0:
                return True
        elif c == '{':
            brace += 1
        elif c == '}':
            brace -= 1
            if brace < 0:
                return True
        elif c == '|':
            bars += 1
        i += 1
    return paren != 0 or brace != 0 or (bars % 2 == 1 and body.endswith('|'))


def rejected(body):
    """Why the app's inline guard rejects this span body (escapes already applied), or '' if it is kept."""
    if len(body) > 60:
        return 'longer than 60 characters'
    if not body or body != body.strip():
        return 'space just inside a delimiter'
    if '`' in body or '\\(' in body or re.search(r'\\[\[|.+*?0-9]', body):
        return 'contains ` or \\( or a backslash before one of [|.+*?0-9'
    if re.search(r'(?:(?<![_^])[-+*]|[=<>/^_({\[,:;\\])$', body):
        return 'ends with an operator or an opening bracket'
    if re.search(r'[=!]~|&&|[@#"]|\\\\|(?:^|[\s(=,])\'|[\s\'"(/\[=,;]\^(?!\{)|(?:^|[\s({|&])!$', body):
        return 'contains a character the guard treats as prose (" @ # \\\\ or a stray prime)'
    if re.search(r'\*\*|__|~~|\]\(|</?[A-Za-z][A-Za-z0-9-]*(?:\s[^<>]*)?/?>|<[!?]', body):
        return 'contains Markdown or HTML'
    if unbalanced(body):
        return 'unbalanced brackets'
    simple = (len(body) == 1 and body.isalpha()) or (not body[0].isdigit() and ARITH.match(body) is not None)
    if body[0] == '{' or (body[0] == '(' and not simple and not re.search(r'\\[a-zA-Z]|\^', body)):
        return 'starts with { or ('
    if simple:
        return ''
    texy = re.search(r'[\\^{}=<>|!+]', body) or re.search(
        r'(?<![A-Za-z0-9_])(?:[a-z]_[A-Za-z0-9]|[A-Z]_[a-z0-9])(?![A-Za-z0-9_])|(?<![A-Za-z0-9_])[A-Za-z]_\{', body)
    if not texy:
        return 'looks like plain text: add a TeX mark (e.g. {} at the end) or write it without math'
    if WORD.search(outside_braces(body)) or re.search(r'(?<!\\)%', body):
        return 'contains a plain word of four letters or a %'
    return ''


def unescape(text):
    return re.sub(r'\\([!-/:-@\[-`{-~])', r'\1', text)


def blocks(lines):
    """Yield (first line number, kind, list of (line number, text)) for paragraphs, list items, cells, headings."""
    block, fence = [], False

    def flush():
        nonlocal block
        if block:
            kind = 'table' if block[0][1].lstrip().startswith('|') else 'text'
            yield block[0][0], kind, block
        block = []

    for n, line in enumerate(lines, 1):
        if line.lstrip().startswith('```'):
            yield from flush()
            fence = not fence
            continue
        if fence:
            continue
        if not line.strip():
            yield from flush()
            continue
        if re.match(r'\s*(?:[-*+]|\d+\.)\s', line) or line.startswith('#'):
            yield from flush()
        block.append((n, line))
        if line.startswith('#'):
            yield from flush()
    yield from flush()


def segments(text):
    """Split a block's text the way Markdown splits text nodes: at code spans, strong markers and link syntax."""
    text = re.sub(r'^\s*(?:[-*+]|\d+\.|#+|>)\s+', '', text, flags=re.M)
    parts = re.split(r'`+[^`]*`+|\*\*|!?\[([^\]$]*)\]\([^)]*\)', text)
    return [p for p in parts if p]


def lint_inline(segment):
    """Problems in one text node: emulate escape processing, sequential $ pairing and the guard."""
    problems = []
    for m in re.finditer(r'(?<!\$)\$([^$]+)\$(?!\$)', segment):
        raw = m.group(1)
        eaten = sorted({c for c in re.findall(r'\\([!-/:-@\[-`{-~ ])', raw) if c not in '\\'})
        if eaten and not re.search(r'\\\\', raw):
            escapes = ' '.join('\\' + c for c in eaten)
            problems.append(f'escape eaten by Markdown ({escapes}): ${raw[:50]}$')
        if '*' in raw:
            problems.append(f'* in inline math pairs as emphasis; use \\ast: ${raw[:50]}$')
    text = unescape(segment)
    pos = text.find('$')
    while pos != -1:
        if text.startswith('$$', pos):
            pos = text.find('$', pos + 2)
            continue
        close = text.find('$', pos + 1)
        if close == -1:
            if not text[pos + 1:pos + 2].isdigit():
                problems.append(f'unpaired $: {text[pos:pos + 50]!r}')
            break
        body = text[pos + 1:close]
        if is_money(body):
            pos = text.find('$', close + 1)
            continue
        why = rejected(body) if '\n' not in body.strip('\n') or len(body) <= 60 else 'longer than 60 characters'
        before = text[pos - 1] if pos > 0 else ' '
        after = text[close + 1] if close + 1 < len(text) else ' '
        if not why and (after.isalnum() or before.isalnum()):
            why = 'a letter or digit is glued to a delimiter'
        if not why and (before in GLUE or after in GLUE):
            why = 'a hyphen or quotation mark is glued to a delimiter (write "period $2^n$", not "period-$2^n$")'
        if why:
            # In the app the closing $ now opens the next candidate, so the rest of the text node may show raw.
            # Report this span and go on as if it were fixed, to list the independent problems.
            problems.append(f'{why}: ${body[:60]}$')
        pos = text.find('$', close + 1)
    return problems


def lint(path):
    lines = open(path, encoding='utf-8', errors='replace').read().replace('\r\n', '\n').split('\n')
    out = []
    for n, line in enumerate(lines, 1):
        bad = [c for c in line if ord(c) < 32 and c != '\t']
        if bad:
            out.append((n, f'control character {ord(bad[0]):#04x} (a non-raw string ate a backslash: \\ast -> BEL + st)'))
        if re.fullmatch(r'\s*\$\$[^$]+\$\$\s*', line) and n < len(lines) and lines[n].strip():
            out.append((n, 'no blank line after one-line display math: the next line joins its paragraph (shown raw)'))
    for first, kind, block in blocks(lines):
        text = re.sub(r'`+[^`]*`+', '`code`', '\n'.join(t for _, t in block))
        if '$$' in text:
            alone = re.fullmatch(r'\s*(?:[-*+]\s+)?\$\$[^$]+\$\$\s*', text) and text.strip().startswith('$$')
            if not alone:
                out.append((first, 'display $$...$$ is not a paragraph of its own (shown raw)'))
            text = re.sub(r'\$\$[^$]*\$\$', ' ', text)
        cells = text.split('\n') if kind == 'table' else [text]
        for cell_line in cells:
            if kind == 'table':
                for m in re.finditer(r'\$([^$]*)\$', cell_line):
                    if '|' in m.group(1) and '\\|' not in m.group(1):
                        out.append((first, f'| inside math in a table splits the cell; use \\vert: ${m.group(1)[:40]}$'))
                cell_parts = [c.replace('\\|', '|') for c in re.split(r'(?<!\\)\|', cell_line)]  # GFM pipe escape
            else:
                cell_parts = [cell_line]
            for cell in cell_parts:
                for seg in segments(cell):
                    for p in lint_inline(seg):
                        out.append((first, p))
    return out


NUMBERS = re.compile(r'[-+\u2212]?[\d.,%]+(?:\s*(?:[,;]|\u2192|-|\u2013|to)?\s*[-+\u2212]?[\d.,%]+)*')


def as_text(body):
    """The span written as plain text when it is only numbers (and percentages, lists, arrows), else None."""
    t = re.sub(r'\\(?:space|thinspace|medspace|enspace|quad|,|;| )', ' ', body)
    t = t.replace('\\%', '%').replace('\\to', '\u2192').replace('\\pm', '\u00b1')
    t = re.sub(r'\s*([\u2192\u00b1])\s*', r' \1 ', re.sub(r'\s+', ' ', t)).strip()
    if re.fullmatch(r'[-+\u2212]?[\d.,%]+(?:\s*(?:,|;|\u2192|\u00b1|-|\u2013)?\s*[-+\u2212]?[\d.,%]+)*', t):
        return re.sub(r'(^|[\s,(])-(?=\d)', '\\1\u2212', t)
    return None


def lead_group(body):
    """Index just past the bracket group that opens the body, or -1."""
    depth = 0
    for k, c in enumerate(body):
        if c in '([{':
            depth += 1
        elif c in ')]}':
            depth -= 1
            if depth == 0:
                return k + 1
    return -1


def plain_math_fix(body):
    """Make a span the guard rejects acceptable without changing what it shows, or None to write it as text."""
    if as_text(body) is not None:
        return None
    body = re.sub(r'(\{\})+$', '', body)
    if body.startswith('{'):
        end = lead_group(body)
        if end > 0 and re.fullmatch(r'\{[\w.]+\}', body[:end]):
            body = body[1:end - 1] + body[end:]
    if body[:1] in '([' and not rejected(unescape(body)) == '':
        end = lead_group(body)
        if end > 0:
            body = '\\left' + body[0] + body[1:end - 1] + '\\right' + body[end - 1] + body[end:]
    body = re.sub(r'(?<![A-Za-z0-9_\\])([A-Za-z])_([A-Za-z0-9])(?![A-Za-z0-9_{])', r'\1_{\2}', body)
    if rejected(unescape(body)).startswith(('looks like plain text', 'starts with')):
        body += '{}'
    return body


def is_money(body):
    """A $ pair that is two dollar amounts with prose between them, which renders as plain text anyway."""
    return bool(re.match(r'\d', body)) and bool(re.search(r'(?<![\\A-Za-z])[A-Za-z]{3,}\b', body)) and ' ' in body


def is_prose(body):
    """Two plain words outside commands: the $ signs are mispaired (a dollar amount, a stray $), so do not touch it."""
    bare = re.sub(r'\\[A-Za-z]+|\{[^{}]*\}', ' ', body)
    return len(re.findall(r'(?<![A-Za-z])[A-Za-z]{4,}(?![A-Za-z])', bare)) >= 2


def fix_inline(body, table=False):
    if is_money(body) or is_prose(body):
        return '$' + body + '$'
    body = re.sub(r'[ \t]*\n[ \t]*', ' ', body)
    if re.search(r'\\\\', body):
        if '\\begin' not in body:
            return '$' + body + '$'
        body = re.sub(r'\\\\\s*', r'\\cr ', body)  # Markdown eats one backslash of \\; \cr is the same row break
    body = re.sub(r'\\([,;!{}: >])' if table else r'\\([,;!{}|: >])', lambda e: ESCAPE_FIX[e.group(1)], body)
    if table:
        body = re.sub(r'(?<!\\)\|', r'\\vert ', body)
    if '*' in body:
        body = body.replace('*', r'\ast ')
    body = re.sub(r'\\([A-Za-z]+) +(?=[^A-Za-z\s]|$)', r'\\\1', body.strip())
    body = re.sub(r'\\(thinspace|medspace|enspace|space)$', '', body).strip()
    trail = ''
    m = re.fullmatch(r'(.*?\S)\s*(=)', body)
    if m and rejected(unescape(body)).startswith('ends with'):
        body, trail = m.group(1), ' ='
    if table and len(unescape(body)) > 60:  # no display math in a table: shorten instead
        body = re.sub(r'\\[lr]?vert\s?', lambda e: '\\|', body)
        body = re.sub(r'\\thinspace\s?(?=[A-Za-z])', ' ', body)
        body = re.sub(r'\\thinspace\s?|(?<=[=<>+-]) | (?=[=<>+-])', '', body)
    if not table and len(unescape(body)) > 60:
        return '$$' + body + '$$' + trail  # split_display then gives it a paragraph of its own
    why = rejected(unescape(body))
    if why.startswith(('looks like plain text', 'starts with', 'contains a plain word')):
        text = as_text(body)
        if text is not None:
            return text + trail
        if not why.startswith('contains a plain word'):
            body = plain_math_fix(body)
    return '$' + body + '$' + trail


def split_display(para):
    """Move each $$...$$ that shares a paragraph with text into a paragraph of its own. Only the display and any text
    that shared its line are (re)indented, to the list item's content column; other lines keep their indentation."""
    if '$$' not in para or para.lstrip().startswith('|') or re.fullmatch(r'\s*(?:[-*+]\s+|\d+\.\s+)?\$\$[^$]+\$\$\s*', para):
        return para
    first = para.lstrip('\n').split('\n', 1)[0]
    item = re.match(r'(\s*)(?:[-*+]|\d+\.)\s+', first)
    indent = ' ' * len(item.group(0)) if item else re.match(r'\s*', first).group(0)

    def place(m):
        before = m.string[:m.start()]
        line_start = before.rfind('\n') + 1
        cur = re.match(r'\s*', before[line_start:]).group(0)
        here = indent if before[line_start:].strip() or not item else cur or indent
        display = ' '.join(m.group(0).split())
        after = m.string[m.end():]
        tail = '' if after.startswith('\n') or not after.strip() else '\n\n' + here
        return '\n\n' + here + display + tail

    para = re.sub(r'\$\$([^$]+)\$\$([.,;:])(?=\s|$)', r'$$\1\2$$', para)
    out = re.sub(r'[ \t]*\$\$[^$]+\$\$[ \t]*', place, para)
    out = re.sub(r'\n[ \t]*\n(?:[ \t]*\n)+', '\n\n', out)
    out = re.sub(r'(\$\$)\n(?!\n)', r'\1\n\n', out)
    return re.sub(r'^\n\n', '', out) if not para.startswith('\n') else out


def fix_text(text):
    """Mechanical fixes outside code: escapes and spaces in inline math, plain-text spans, display math in paragraphs."""
    chunks, fence, buf = [], False, []
    for line in text.split('\n'):
        if line.lstrip().startswith('```'):
            chunks.append((fence, '\n'.join(buf)))
            buf, fence = [], not fence
            chunks.append((True, line))
            continue
        buf.append(line)
    chunks.append((fence, '\n'.join(buf)))
    out = []
    for in_code, chunk in chunks:
        if in_code or '$' not in chunk:
            out.append(chunk)
            continue
        paras = re.split(r'(\n[ \t]*\n)', chunk)
        for k, para in enumerate(paras):
            if k % 2 == 0:
                para = split_display(para)
                codes = []
                para = re.sub(r'`+[^`]*`+', lambda m: codes.append(m.group(0)) or f'\x00{len(codes) - 1}\x00', para)
                para = re.sub(r'(?<![\\$])\$(?!\$)([^$]+?)(?<!\\)\$(?!\$)', lambda m: fix_inline(m.group(1), para.lstrip().startswith('|')), para)
                para = re.sub(r'\x00(\d+)\x00', lambda m: codes[int(m.group(1))], para)
                para = split_display(para)
            out.append(para)
    return _rejoin(chunks, out)


def _rejoin(chunks, out):
    """Rebuild the text: chunks were split on fence lines, paragraphs inside a chunk on blank lines."""
    pieces, k = [], 0
    for in_code, chunk in chunks:
        if in_code or '$' not in chunk:
            pieces.append(out[k])
            k += 1
        else:
            n = len(re.split(r'(\n[ \t]*\n)', chunk))
            pieces.append(''.join(out[k:k + n]))
            k += n
    return '\n'.join(pieces)


def main(argv):
    sys.stdout.reconfigure(encoding='utf-8')
    fix = '--fix' in argv
    paths = [a for a in argv if a != '--fix']
    bad = 0
    for path in paths:
        if fix:
            raw = open(path, encoding='utf-8').read()
            new = fix_text(raw.replace('\r\n', '\n'))
            if new != raw.replace('\r\n', '\n'):
                open(path, 'w', encoding='utf-8', newline='\n').write(new)
        for line, msg in lint(path):
            print(f'{path}:{line}: ' + msg.replace('\n', ' '))
            bad += 1
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
