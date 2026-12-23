"""Run a documented tool under the job scheduler: py -3.12 tools/jobs/run_tool.py ...

    run_tool.py --list                      one line per tool (purpose, arguments, runtime)
    run_tool.py TOOL --selftest             run the tool's selftest (spec "selftest_cmd": a full command, else "selftest": arguments
                                            appended to cmd, default --help) and report PASS/FAIL
    run_tool.py --selftest-all              every tool's selftest in turn (a few minutes; BelowNormal)
    run_tool.py TOOL [--name JOB] [--queue] -- ARGS...   submit through tools/streams/jobs.sh (BelowNormal, at most 6 live)
    run_tool.py TOOL --now -- ARGS...       run in this process tree (for short tools; still BelowNormal)

Each tool has a spec tools/jobs/TOOL.json (cmd, args, purpose, runtime, selftest). See tools/jobs/README.md.
The job's output and exit code are recorded by jobs.sh (research/_jobs/NAME.out); `bash tools/streams/jobs.sh status`.
"""
import ctypes, json, pathlib, subprocess, sys, time

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parents[1]
BELOW_NORMAL = 0x4000
GIT_BASH = next((p for p in (r'C:\Program Files\Git\bin\bash.exe', r'C:\Program Files (x86)\Git\bin\bash.exe') if pathlib.Path(p).exists()), 'bash')


def fix(cmd):
    return [GIT_BASH if c == 'bash' else c for c in cmd]  # System32 bash.exe is WSL; scripts need Git for Windows' bash


def specs():
    return {p.stem: json.loads(p.read_text(encoding='utf-8')) for p in sorted(HERE.glob('*.json'))}


def run_selftest(tool, s):
    cmd = s['selftest_cmd'] if 'selftest_cmd' in s else s['cmd'] + s.get('selftest', ['--help'])
    r = subprocess.run(fix(cmd), cwd=REPO, capture_output=True, text=True, encoding='utf-8', errors='replace', timeout=900,
                       creationflags=BELOW_NORMAL)
    ok = r.returncode == 0
    print(f"{'PASS' if ok else 'FAIL'} {tool} --selftest exit {r.returncode}" + ('' if ok else '\n' + (r.stderr or r.stdout)[-400:]), flush=True)
    return 0 if ok else 1


def main(argv):
    if not argv or argv[0] in ('-h', '--help'):
        print(__doc__); return 0
    S = specs()
    if sys.platform == 'win32':
        ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), BELOW_NORMAL)
    if argv[0] == '--list':
        for k, s in S.items():
            print(f"{k:24} {s['purpose']}\n{'':24} args: {s['args']}  [{s['runtime']}]")
        return 0
    if argv[0] == '--selftest-all':
        bad = []
        for k in S:
            if run_selftest(k, S[k]) != 0:
                bad.append(k)
        print('selftest-all:', 'PASS' if not bad else 'FAIL ' + ', '.join(bad), f'({len(S) - len(bad)}/{len(S)})')
        return 1 if bad else 0
    tool = argv[0]
    if tool not in S:
        print('unknown tool', tool, '; known:', ', '.join(S), file=sys.stderr); return 2
    s = S[tool]; rest = argv[1:]
    if '--selftest' in rest:
        return run_selftest(tool, s)
    args = rest[rest.index('--') + 1:] if '--' in rest else []
    if '--now' in rest or s.get('submits_itself'):
        return subprocess.run(fix(s['cmd']) + args, cwd=REPO, creationflags=BELOW_NORMAL).returncode
    name = rest[rest.index('--name') + 1] if '--name' in rest else f"{tool}-{time.strftime('%m%d-%H%M%S')}"
    q = ['--queue'] if '--queue' in rest else []
    return subprocess.run([GIT_BASH, 'tools/streams/jobs.sh', 'submit', name] + q + ['--'] + fix(s['cmd']) + args, cwd=REPO).returncode


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
