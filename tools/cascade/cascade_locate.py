"""Sample-based flip and merge locators on pipeline solve jobs (registered tool: cascade_locate).

Every system is a dynsys-library id with parameters (and optionally a preset); this tool defines no model. Samples come
from `dynsyslab-cli run` solve jobs (forced: stroboscopic samples; section: Poincare returns of an autonomous flow). The
primary instruments are the native `flip_cascade`, `poincare_cascade`, `map_cascade` and `band_merges`; use this to
continue a cascade past the levels they follow, to cross-check them, or to scan a parameter.

  scan SPEC.json OUT.json       classification (period p or n bands) along a parameter sweep with continuation
  flips SPEC.json OUT.json      mode multiplier (mu(A) = -1 from transients), splitting (d^2 -> 0 past the flip) or
                                extend (add levels to known flips)
  merges SPEC.json OUT.json     mode bands (bisection of the band count) or gap (extrapolate the class gap to zero)
  summarize OUT.json            run-length summary of a scan ("amp:period ... amp:cN")
  py -3.12 tools/cascade/cascade_locate.py --selftest

SPEC.json: {"provider": {"kind": "forced", "system": ID, "parameters": {...}, "freq": f, "start": [...], "angles": [...],
  "preset": P, "max_step": h}  or  {"kind": "section", "system": ID, "parameters": {...}, "par": NAME, "start": [...],
  "dt": h, "component": i, "value": c, "direction": -1, "tret": T}, and per command
  scan:   "amps": [lo, hi, n], "settle", "keep", "down", "method"
  flips:  "mode", "p", "amps" | "guess","step","sign","coord" | "flips","periods","levels", "iters"
  merges: "mode", "flips", "c_inf", "levels" (bands) | "j", "coord", "p0", "nret"}

Algorithms and references are in flips.py, merges.py and classify.py (Feigenbaum 1978; Guckenheimer and Holmes 1983;
Schmid 2010; Grossmann and Thomae 1977; Lorenz 1980). Replaces survey-forced/{lib,scan,summ,flipfit,extend,merges,
state_at}.py, survey-flows/{flows,casc,flow_flips,flow_merges,dense,dense2d,scan,scan2,t1,chk_chua}.py,
windows/window_cascade.py (flips.bisect_flip) and program/questions/q1_gap.py (classify.sibling_gap).
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import classify as cl  # noqa: E402
import flips as fl  # noqa: E402
import merges as mg  # noqa: E402
from samples import Forced, Section, samples  # noqa: E402


def make_provider(p):
    if p['kind'] == 'forced':
        return Forced(p['system'], p['parameters'], p['freq'], p['start'], p.get('angles', ()), p.get('preset'),
                      p.get('model_period'), p.get('max_step'), p.get('rtol', 1e-10), p.get('atol', 1e-12))
    if p['kind'] == 'section':
        return Section(p['system'], p['parameters'], p['par'], p['start'], p['dt'], p['component'], p.get('value', 0.0),
                       p.get('direction', -1), p['tret'], p.get('angles', ()))
    raise ValueError('provider kind must be forced or section (systems come from the dynsys library)')


def scan(spec):
    prov = make_provider(spec['provider'])
    lo, hi, n = spec['amps']
    amps = np.linspace(lo, hi, int(n))
    if spec.get('down'):
        amps = amps[::-1]
    x, rows = list(prov.start), []
    for a in amps:
        try:
            v = prov.run(float(a), spec['settle'] + spec['keep'], x)
        except Exception as e:                      # a failed solve restarts from the initial state
            rows.append({'amp': float(a), 'error': str(e)[-200:]})
            x = list(prov.start)
            continue
        s = samples_after(prov, v, spec['settle'])
        c = cl.classify(s, prov.angles, ptol=1e-6, method=spec.get('method', 'mixing'))
        rows.append({'amp': float(a), **c, 'min': s.min(0).tolist(), 'max': s.max(0).tolist()})
        x = v[-1].tolist() if np.all(np.isfinite(v[-1])) else list(prov.start)
        print(f"{a:.6f} {c}", flush=True)
    return {'spec': spec, 'rows': rows}


def samples_after(prov, v, settle):
    from samples import wrap
    return wrap(v[settle:], prov.angles)


def summarize(res):
    out, prev = [], None
    for r in res['rows']:
        tag = 'E' if 'error' in r else str(r['period']) if r['kind'] == 'periodic' else f"c{r['bands']}"
        if tag != prev:
            out.append(f"{r['amp']:.4g}:{tag}")
            prev = tag
    return ' '.join(out)


def flips_cmd(spec):
    prov = make_provider(spec['provider'])
    mode = spec.get('mode', 'multiplier')
    if mode == 'multiplier':
        r = fl.flip_from_multiplier(prov, spec['p'], spec['amps'], spec.get('iters', 700), spec.get('start'))
        return {'flip': r['flip'], 'residual': r['residual'], 'points': r['points'], 'rows': r['rows']}
    if mode == 'splitting':
        return fl.flip_by_splitting(prov, spec.get('coord', 0), spec['p'], spec['guess'], spec['step'], spec.get('sign', 1),
                                    spec.get('nret'))
    g, per, fits = fl.extend_cascade(prov, spec['flips'], spec['periods'], spec['levels'], spec.get('delta_guess', fl.DELTA),
                                     spec.get('start'), spec.get('iters', 700))
    return {'flips': g, 'periods': per, 'fits': fits}


def merges_cmd(spec):
    prov = make_provider(spec['provider'])
    if spec.get('mode', 'bands') == 'gap':
        return mg.merge_by_gap(prov, spec.get('coord', 0), spec['c_inf'], spec['flips'], spec['j'], spec.get('p0', 1),
                               spec.get('nret', 20000), spec.get('method', 'hull'))
    out = mg.merge_by_bands(prov, spec['flips'], spec['c_inf'], spec['levels'], spec.get('settle', 2000), spec.get('keep', 20000),
                            spec.get('rel_tol', 2e-3), spec.get('method', 'hull'), spec.get('p0', 1), spec.get('hi_first'))
    return {str(k): v for k, v in out.items()}


def main(argv):
    if not argv or argv[0] in ('-h', '--help'):
        print(__doc__)
        return 0
    if argv[0] == '--selftest':
        import checks
        bad = checks.run_locate()
        print('cascade_locate selftest:', 'PASS' if not bad else f'FAIL ({bad})')
        return 1 if bad else 0
    cmd = argv[0]
    if cmd == 'summarize':
        print(summarize(json.load(open(argv[1]))))
        return 0
    if cmd not in ('scan', 'flips', 'merges') or len(argv) < 3:
        print(__doc__)
        return 2
    spec = json.load(open(argv[1], encoding='utf-8-sig'))
    res = {'scan': scan, 'flips': flips_cmd, 'merges': merges_cmd}[cmd](spec)
    with open(argv[2], 'w') as f:
        json.dump(res, f, indent=1, default=float)
    print('written', argv[2])
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
