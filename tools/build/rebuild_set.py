"""Which objects does an edit of FILE rebuild? Reads `ninja -t deps` of a build directory (no compile, no regeneration).

Usage: python tools/build/rebuild_set.py BUILD_DIR FILE
Prints one line per object that records FILE as a header dependency (or has it as its source), in the form
`[n/N] Building CXX object <path>` so tools/build/time-edit.sh and timing-suite.sh can count them by target.
"""
import os, subprocess, sys

build, target = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
norm = lambda p: os.path.normcase(os.path.normpath(os.path.join(build, p)))
want = norm(target)
ninja = os.environ.get('NINJA') or 'ninja'
text = subprocess.run([ninja, '-C', build, '-t', 'deps'], capture_output=True, text=True, errors='replace').stdout
hits, current, hit = [], None, False
source = os.path.basename(target) + '.obj' if target.endswith(('.cpp', '.cc')) else None
for line in text.splitlines():
    if line and not line.startswith(' '):
        if current and hit: hits.append(current)
        current = line.split(': #deps')[0].strip()
        hit = bool(source) and current.endswith('/' + source)
    elif line.strip() and not hit and norm(line.strip()) == want:
        hit = True
if current and hit: hits.append(current)
for i, obj in enumerate(hits, 1):
    print(f'[{i}/{len(hits)}] Building CXX object {obj.replace("/", chr(92))}')
