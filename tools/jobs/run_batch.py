"""Fan a batch of registered-tool runs out through the job scheduler (py -3.12 tools/jobs/run_batch.py BATCH.json [--dry-run]).

One JSON file describes many runs of the tools in tools/jobs/*.json; every run is submitted with
`tools/streams/jobs.sh submit NAME --queue --resume --output OUT --timeout T [--progress FILE] -- CMD` so that
  - at most 6 run at once (the scheduler's global slot count, BelowNormal, never High; queued runs wait for a slot),
  - a run whose last exit was 0 and whose output exists is skipped on resubmission (`resumed`), so an interrupted batch is
    simply submitted again,
  - a tool whose spec has "progress_option" (for instance --progress=) gets a heartbeat file that `jobs.sh status` shows.
The batch file:
    {"prefix": "scan1", "timeout": 3600, "jobs": [
        {"name": "q3", "tool": "hr_exponent_scan", "args": ["profile", "quadratic", "research/x/q3.json", "--j=3"], "output": "research/x/q3.json"},
        {"tool": "hr_exponent_scan", "template": ["profile", "{family}", "research/x/{family}-{j}.json", "--j={j}"],
         "output": "research/x/{family}-{j}.json", "grid": {"family": ["quadratic", "sine"], "j": [1, 2, 3]}}]}
A `grid` entry expands to the Cartesian product (names prefix-tool-k). --dry-run prints the commands only. --remote relays a run to the
worker PC as `tool:NAME` (REMOTE_JOBS.md; needs DYNSYSLAB_CLI and DYNSYSLAB_COORDINATOR, the tool spec needs "remote_ok"); that path
is untested here. Wait for a run with `bash tools/streams/jobs.sh wait NAME` in the background; do not poll.
"""
import itertools
import json
import os
import pathlib
import subprocess
import sys

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parents[1]
GIT_BASH = next((p for p in (r'C:\Program Files\Git\bin\bash.exe', r'C:\Program Files (x86)\Git\bin\bash.exe') if pathlib.Path(p).exists()), 'bash')


def expand(batch):
    out = []
    for n, j in enumerate(batch['jobs']):
        if 'grid' in j:
            keys = list(j['grid'])
            for combo in itertools.product(*[j['grid'][k] for k in keys]):
                sub = dict(zip(keys, combo))
                tag = '-'.join(str(v).replace('.', 'p') for v in combo)
                out.append(dict(name=f"{j.get('name', j['tool'])}-{tag}", tool=j['tool'],
                                args=[a.format(**sub) for a in j['template']], output=j.get('output', '').format(**sub)))
        else:
            out.append(dict(name=j.get('name', f"{j['tool']}-{n}"), tool=j['tool'], args=j['args'], output=j.get('output', '')))
    return out


def command(run, spec, prefix, timeout, remote):
    name = f"{prefix}-{run['name']}"
    args = list(run['args'])
    cmd = [GIT_BASH, 'tools/streams/jobs.sh', 'submit', name, '--timeout', str(timeout)]
    if remote:
        if not spec.get('remote_ok'):
            raise SystemExit(f"tool {run['tool']} has no remote_ok in its spec")
        cmd += ['--remote'] + (['--expect', run['output']] if run['output'] else []) + ['--', 'tool:' + run['tool']] + args
        return name, cmd
    cmd += ['--queue', '--resume']
    if run['output']:
        cmd += ['--output', run['output']]
    if spec.get('progress_option'):
        prog = f"research/_jobs/{name}.progress"
        cmd += ['--progress', prog]
        args.append(spec['progress_option'] + prog)
    return name, cmd + ['--'] + spec['cmd'] + args


def main(argv):
    if not argv or argv[0] in ('-h', '--help'):
        print(__doc__)
        return 0
    batch = json.load(open(argv[0], encoding='utf-8'))
    specs = {p.stem: json.loads(p.read_text(encoding='utf-8')) for p in HERE.glob('*.json')}
    runs = expand(batch)
    bad = [r['tool'] for r in runs if r['tool'] not in specs]
    if bad:
        print('unknown tools:', sorted(set(bad)), file=sys.stderr)
        return 2
    rc = 0
    for r in runs:
        name, cmd = command(r, specs[r['tool']], batch.get('prefix', 'batch'), int(batch.get('timeout', 3600)), '--remote' in argv)
        if '--dry-run' in argv:
            print(' '.join(cmd))
            continue
        res = subprocess.run(cmd, cwd=REPO, capture_output=True, text=True, encoding='utf-8', errors='replace')
        print((res.stdout or res.stderr).strip().splitlines()[-1] if (res.stdout or res.stderr).strip() else f'{name}: exit {res.returncode}')
        rc = rc or (1 if res.returncode else 0)
    print(f"{len(runs)} runs {'listed' if '--dry-run' in argv else 'submitted'}; `bash tools/streams/jobs.sh status` shows them")
    return rc


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
