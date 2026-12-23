"""Run cascade requests through the compiled pipeline (registered tool: cascade_run).

The native operations do the numerics; this writes the request, runs it at BelowNormal and stores the result.

  run REQUEST.json OUT.json                 any analytic query (flip_cascade, poincare_cascade, map_cascade, ...)
  flip NAME PARAMS_JSON FREQ INIT_JSON ANGLES_JSON LO HI STEP OUT.json [--levels=12 --spp=256 --orbit-tol=1e-11 --preset=P
       --request=REQ.json]                  flip_cascade of a driven system (the amplitude is the parameter; FREQ may be 1/6.2831853)
  poincare NAME PARAMS_JSON PARAM LO HI SECTION_JSON INIT_JSON STEP OUT.json [--levels=6 --merges=JSON --request=REQ.json]
                                            poincare_cascade of an autonomous flow (SECTION_JSON {"component","value","direction"})
  map FAMILY START STEP OUT.json [--levels=12 --merges=8]
                                            map_cascade (double-double flips and merges of logistic, quadratic, sine, henon, ...)
  profile-requests REQUEST.json CASCADE.json OUTDIR [--seeds=240 --max-levels=10 --tag=inf]
                                            one renormalization_profile request per flip of a flip_cascade result
  profile-table DIR [--tag=inf --lam=-1.6011913280732337 --b=B]
                                            markdown table of the renormalization_profile outputs DIR/TAG_m*.json (multiplier
                                            against the Feigenbaum fixed point's g*'(x*) = lam, distances, fold gap, cost)
  py -3.12 tools/cascade/cascade_run.py --selftest

Replaces the research scripts survey-forced/runc.py, program/run_recovered.py, program/questions/q6_cascades.py and
program/renormalization/{make_jobs,tabulate}.py. References: Feigenbaum 1978, J. Stat. Phys. 19:25 (cascades);
Collet, Eckmann and Koch 1981, J. Stat. Phys. 25:1 (the planar case); Lanford 1982, Bull. AMS 6:427 (the fixed point).
"""
import json
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pipeline as pl  # noqa: E402


def opt(args, name, default=None, cast=str):
    for a in args:
        if a.startswith(f'--{name}='):
            return cast(a.split('=', 1)[1])
    return default


def number(s):
    """'0.159' or '1/6.283185307179586' -> float."""
    num, _, den = s.partition('/')
    return float(num) / float(den or 1)


def store(path, obj):
    with open(path, 'w') as f:
        json.dump(obj, f, indent=1)


def execute(query, out, save_request=None):
    if save_request:
        store(save_request, query)
    res = pl.run_analytic(query)
    store(out, res)
    if 'error' in res:
        print('ERROR', res['error'])
        return 1
    print(f"{query['operation']}: {len(res.get('flips', []))} flips, {len(res.get('merges', []))} merges -> {out}")
    return 0


def profile_table(d, tag='inf', lam=-1.6011913280732337, b=None):
    rows, prev, lines = [], None, ['| m | period | mu_u | mu_u - lam | ratio | d_affine | d_even | fold gap | b^p | seconds |',
                                   '|---|---|---|---|---|---|---|---|---|---|']
    for m in range(12):
        p = os.path.join(d, f'{tag}_m{m}.json')
        if os.path.exists(p):
            try:
                r = json.load(open(p))
            except ValueError:
                continue
            rows.append((m, r))
    for m, r in rows:
        if 'error' in r:
            lines.append(f"| {m} | {r['error']} |")
            continue
        e = r['unstable'] - lam
        ratio = '' if prev is None else f'{e / prev:.3f}'
        prev = e
        bp = f"{b ** r['period']:.1e}" if b else ''
        lines.append(f"| {m} | {r['period']} | {r['unstable']:.10f} | {e:.2e} | {ratio} | {r['distance_affine']:.2e} | "
                     f"{r['distance_even']:.2e} | {r['fold_gap']:.2e} | {bp} | {r.get('seconds', 0):.0f} |")
    return '\n'.join(lines)


def selftest():
    import tempfile
    q = pl.flip_cascade_request('duffing', {'delta': 0.1}, 1 / (2 * math.pi), [1.0, 0.0], [], [1.0, 2.0], 0.1)
    assert q['operation'] == 'flip_cascade' and q['system']['driver']['amplitude'] == 1.0 and q['levels'] == 12
    q = pl.map_cascade_request('logistic', 2.8, 0.01, 6, 3)
    assert q['family'] == {'name': 'logistic'} and q['merges'] == 3
    q = pl.poincare_cascade_request('rossler', {'a': 0.2}, 'c', [2.5, 4.3], {'component': 1, 'value': 0, 'direction': -1},
                                    [1, 1, 0], 0.02, merges={'levels': 1})
    assert q['merges'] == {'levels': 1} and q['parameter_range'] == [2.5, 4.3]
    req = pl.flip_cascade_request('nonlinear_pendulum', {'damping_n_m_s': 0.75}, 0.159, [0, 0], [0], [1, 2], 0.1)
    cas = {'flips': [{'period': 1, 'amplitude': 1.0, 'cycle': [[0.0, 0.0]]}, {'period': 2, 'amplitude': 1.1, 'state': [0.1, 0.0]}]}
    pr = pl.profile_requests(req, cas, tag='t')
    assert list(pr) == ['profile_t_m0.json', 'profile_t_m1.json'] and pr['profile_t_m1.json']['period'] == 2
    assert abs(pr['profile_t_m1.json']['seed_offset'] - 1e-6 / 2.5029) < 1e-12
    with tempfile.TemporaryDirectory() as d:
        store(os.path.join(d, 't_m0.json'), {'unstable': -1.6011913, 'period': 1, 'distance_affine': 1e-3, 'distance_even': 1e-3, 'fold_gap': 0.1})
        store(os.path.join(d, 't_m1.json'), {'unstable': -1.6011913 + 1e-3, 'period': 2, 'distance_affine': 1e-4, 'distance_even': 1e-4, 'fold_gap': 0.05})
        t = profile_table(d, 't', b=0.5).splitlines()
        assert len(t) == 4 and '1.00e-03' in t[3]
    assert abs(number('1/6.283185307179586') - 1 / (2 * math.pi)) < 1e-15 and number('0.25') == 0.25
    assert pl.flip_values({'flips': [{'amplitude': 1.0}, {'parameter_value': 2.0}, {'parameter': 3.0}]}) == [1.0, 2.0, 3.0]
    print('PASS cascade_run: request builders, profile requests, profile table, flip_values')
    return 0


def main(argv):
    if not argv or argv[0] in ('-h', '--help'):
        print(__doc__)
        return 0
    if argv[0] == '--selftest':
        return selftest()
    cmd, a = argv[0], [x for x in argv[1:] if not x.startswith('--')]
    save = opt(argv, 'request')
    if cmd == 'run':
        return execute(json.load(open(a[0], encoding='utf-8-sig')), a[1])
    if cmd == 'flip':
        name, params, freq, init, angles, lo, hi, step, out = a
        q = pl.flip_cascade_request(name, json.loads(params), number(freq),
                                    json.loads(init), json.loads(angles), [float(lo), float(hi)], float(step),
                                    opt(argv, 'levels', 12, int), spp=opt(argv, 'spp', 256, int),
                                    preset=opt(argv, 'preset'), orbit_tol=opt(argv, 'orbit-tol', 1e-11, float))
        return execute(q, out, save)
    if cmd == 'poincare':
        name, params, par, lo, hi, section, init, step, out = a
        merges = opt(argv, 'merges')
        q = pl.poincare_cascade_request(name, json.loads(params), par, [float(lo), float(hi)], json.loads(section),
                                        json.loads(init), float(step), opt(argv, 'levels', 6, int),
                                        json.loads(merges) if merges else None)
        return execute(q, out, save)
    if cmd == 'map':
        family, start, step, out = a
        return execute(pl.map_cascade_request(family, float(start), float(step), opt(argv, 'levels', 12, int),
                                              opt(argv, 'merges', 8, int)), out, save)
    if cmd == 'profile-requests':
        req, cas, outdir = a
        os.makedirs(outdir, exist_ok=True)
        qs = pl.profile_requests(json.load(open(req, encoding='utf-8-sig')), json.load(open(cas, encoding='utf-8-sig')),
                                 opt(argv, 'seeds', 240, int), opt(argv, 'max-levels', 10, int), tag=opt(argv, 'tag', 'inf'))
        for name, q in qs.items():
            store(os.path.join(outdir, name), q)
        print('written', len(qs), 'requests to', outdir)
        return 0
    if cmd == 'profile-table':
        print(profile_table(a[0], opt(argv, 'tag', 'inf'), opt(argv, 'lam', -1.6011913280732337, float), opt(argv, 'b', None, float)))
        return 0
    print(__doc__)
    return 2


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
