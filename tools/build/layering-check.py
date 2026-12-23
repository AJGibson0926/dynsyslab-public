"""Layering gate: the computational core must not include UI code (docs/BUILD_SPEED.md).

native/ (the core) and workflow/ (the services over it) may include nothing from the Viewer, the shared UI or the Workbench;
the Viewer and the Workbench may include the core. A UI header edit therefore recompiles no core target. Exit 1 on a violation.
Usage: py -3.12 tools/build/layering-check.py
"""
import os, re, sys
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
UI = re.compile(r'^\s*#\s*include\s*[<"](dynsyslab_viewer/|dynsyslab_compute/|dynsyslab_ui/)', re.M)
bad = []
for core in ('native', 'workflow'):
    for dp, dn, fn in os.walk(os.path.join(ROOT, core)):
        dn[:] = [d for d in dn if d not in ('build', 'third_party')]
        for f in fn:
            if f.endswith(('.cpp', '.hpp', '.h', '.cc')):
                p = os.path.join(dp, f)
                text = open(p, encoding='utf-8', errors='replace').read()
                for m in UI.finditer(text):
                    bad.append(f'{os.path.relpath(p, ROOT)}: {m.group(0).strip()}')
if bad:
    print('core includes UI code:'); print('\n'.join(bad)); sys.exit(1)
print('layering ok: native/ and workflow/ include no Viewer, UI or Workbench header')
