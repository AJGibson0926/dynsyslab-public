"""Header fan-out report: for each header, how many translation units (.cpp) recompile when it changes.

Approximate (regex on #include lines, no preprocessor): good enough to rank the headers whose edits
cost the most. Usage: py -3.12 tools/build/include_fanout.py [--top N] [--dirs DIR ...] [--header NAME]
"""
import argparse, os, re, sys
from collections import defaultdict

INC = re.compile(r'^\s*#\s*include\s*([<"])([^>"]+)[>"]', re.M)
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
DIRS = ['native', 'workflow', 'compute_workbench', 'native_ui', 'viewer']
SKIP = {'build', '.git', 'research', 'archives', 'third_party', 'node_modules'}


def collect(dirs):
    files = {}
    for d in dirs:
        for dp, dn, fn in os.walk(os.path.join(ROOT, d)):
            dn[:] = [x for x in dn if x not in SKIP]
            for f in fn:
                if f.endswith(('.hpp', '.h', '.cpp', '.cc')):
                    files[os.path.join(dp, f)] = None
    return list(files)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--top', type=int, default=25)
    ap.add_argument('--dirs', nargs='*', default=DIRS)
    ap.add_argument('--header')
    a = ap.parse_args()
    files = collect(a.dirs)
    byname = defaultdict(list)       # 'dynsyslab_viewer/Model.hpp' and 'Model.hpp' suffixes
    for p in files:
        parts = p.replace('\\', '/').split('/')
        for k in range(1, 4):
            byname['/'.join(parts[-k:])].append(p)
    inc = {}
    for p in files:
        try:
            txt = open(p, encoding='utf-8', errors='replace').read()
        except OSError:
            continue
        out = []
        for m in INC.finditer(txt):
            name = m.group(2).replace('\\', '/')
            cands = byname.get(name, [])
            if m.group(1) == '"' and not cands:
                cands = byname.get(os.path.basename(name), [])
            if len(cands) > 1:  # prefer same directory, else all (over-approximation)
                same = [c for c in cands if os.path.dirname(c) == os.path.dirname(p)]
                cands = same or cands
            out.extend(cands)
        inc[p] = out
    rev = defaultdict(set)
    for p, outs in inc.items():
        for q in outs:
            rev[q].add(p)

    def tus(h):
        seen, stack = set(), [h]
        while stack:
            x = stack.pop()
            for y in rev.get(x, ()):
                if y not in seen:
                    seen.add(y); stack.append(y)
        return [s for s in seen if s.endswith(('.cpp', '.cc'))]

    rows = []
    for h in files:
        if h.endswith(('.hpp', '.h')):
            if a.header and not h.replace('\\', '/').endswith(a.header):
                continue
            t = tus(h)
            rows.append((len(t), h, t))
    rows.sort(key=lambda r: -r[0])
    for n, h, t in rows[:a.top]:
        print(f'{n:5d}  {os.path.relpath(h, ROOT)}')
        if a.header:
            groups = defaultdict(int)
            for x in t:
                groups[os.path.relpath(os.path.dirname(x), ROOT)] += 1
            for g, c in sorted(groups.items(), key=lambda kv: -kv[1]):
                print(f'         {c:4d} {g}')


if __name__ == '__main__':
    main()
