"""Selftests of the cascade tools on analytic input (no pipeline run, < 60 s). Reference values:
logistic map flips 3, 1 + sqrt(6), 3.5440903596, 3.5644072661 and merges 3.6785735104, 3.5925721841, 3.5748049388 (native
`map_cascade`, double-double; Feigenbaum 1978; Grossmann and Thomae 1977), accumulation 3.5699456718709449 (Briggs 1991),
delta 4.669201609102990. Each check prints PASS/FAIL; `run_locate()` and `run_report()` return the number of failures."""
import numpy as np

import classify as cl
import feigenbaum as fb
import flips as fl
import merges as mg
from samples import crossings, samples

FLIPS = [3.0, 3.4494897427831779, 3.5440903595519226, 3.5644072660954325, 3.5687594195438264, 3.5696916098013967]
MERGES = [3.6785735104283224, 3.5925721841069786, 3.574804938759208]
C_INF = 3.5699456718709449


class _Fixture:
    """Test double of a provider: the recurrence x -> a x (1 - x), standing in for pipeline samples of the library
    system `logistic_map`. It is a fixture of the selftests only, not a model used by any tool."""
    angles = ()
    start = [0.3]

    def run(self, a, n, start=None):
        v, out = (self.start if start is None else start)[0], np.empty((n, 1))
        for i in range(n):
            v = a * v * (1 - v)
            out[i, 0] = v
        return out


LOG = _Fixture()


def _report(name, ok, detail):
    print(('PASS ' if ok else 'FAIL ') + name + ': ' + detail, flush=True)
    return 0 if ok else 1


def check_classify():
    got = {r: cl.classify(samples(LOG, r, 8000, 2000), method='hull') for r in (3.2, 3.5, 3.58, 3.6, 3.7)}
    mix = {r: cl.classify(samples(LOG, r, 8000, 2000), method='mixing')['bands'] for r in (3.58, 3.6)}
    ok = (got[3.2] == {'kind': 'periodic', 'period': 2} and got[3.5]['period'] == 4 and got[3.58]['bands'] == 4
          and got[3.6]['bands'] == 2 and got[3.7]['bands'] == 1 and mix == {3.58: 4, 3.6: 2})
    x = samples(LOG, 3.65, 20000, 2000)
    g1, g2 = cl.sibling_gap(x, 2), cl.sibling_gap(samples(LOG, 3.675, 20000, 2000), 2)
    ok = ok and g1 > g2 > 0 and cl.merge_gap(x, 2)[0] > 0
    return _report('classify', ok, f'bands {[got[r].get("bands", got[r].get("period")) for r in got]}, sibling gap {g1:.4f} > {g2:.4f}')


def check_multiplier_flips():
    f1 = fl.flip_from_multiplier(LOG, 1, [2.8, 2.85, 2.9, 2.93, 2.96])
    f2 = fl.flip_from_multiplier(LOG, 2, [3.40, 3.42, 3.43, 3.44, 3.445])
    ok = abs(f1['flip'] - 3.0) < 1e-6 and abs(f2['flip'] - FLIPS[1]) < 1e-5
    g, per, fits = fl.extend_cascade(LOG, FLIPS[:2], [1, 2], 2, log=lambda *a: None)
    ok = ok and len(g) == 4 and abs(g[2] - FLIPS[2]) < 1e-5 and abs(g[3] - FLIPS[3]) < 3e-5 and per == [1, 2, 4, 8]
    r, _ = fl.bisect_flip(lambda a: (2 - a, None), 2.5, 3.5)
    ok = ok and abs(r - 3.0) < 1e-8
    return _report('flips by multiplier', ok, f'p=1 {f1["flip"]:.8f}, p=2 {f2["flip"]:.8f}, extended {g[2]:.8f} {g[3]:.8f}')


def check_splitting_flip():
    f = fl.flip_by_splitting(LOG, 0, 2, 3.4495, 0.02, 1)
    ok = not f.get('fail') and abs(f['c'] - FLIPS[1]) < 1e-3 and abs(f['c'] - FLIPS[1]) < 5 * f['spread']
    return _report('flip by splitting', ok, f"c = {f.get('c')} (reference {FLIPS[1]:.8f}), spread {f.get('spread')}")


def check_merges():
    out = mg.merge_by_bands(LOG, FLIPS, C_INF, [2, 4], settle=2000, keep=8000, rel_tol=2e-3, log=lambda *a: None)
    ok = abs(out[2]['m'] - MERGES[0]) < 5e-4 and abs(out[4]['m'] - MERGES[1]) < 2e-4
    ok = ok and abs(out[2]['rho'] - 0.9018) < 2e-3
    r = mg.merge_by_gap(LOG, 0, C_INF, FLIPS, 1, nret=8000, log=lambda *a: None)
    ok = ok and abs(r['m'] - MERGES[0]) < 2e-3
    return _report('merges', ok, f"bands {out[2]['m']:.6f} {out[4]['m']:.6f}; gap {r.get('m')}; reference {MERGES[0]:.6f} {MERGES[1]:.6f}")


def check_sections():
    t = np.linspace(0, 40, 801)
    v = np.column_stack([np.cos(t), np.sin(t)])
    X, T = crossings(t, v, v[:, 0])          # x from + to -  at t = pi/2 + 2 pi k
    ref = np.pi / 2 + 2 * np.pi * np.arange(len(T))
    ok = len(T) == 7 and np.max(np.abs(T - ref)) < 1e-6 and np.max(np.abs(X[:, 0])) < 1e-6
    return _report('section crossings', ok, f'{len(T)} crossings, time error {np.max(np.abs(T - ref)):.1e}')


def run_locate():
    return sum(f() for f in (check_classify, check_multiplier_flips, check_splitting_flip, check_merges, check_sections))


def check_numbers():
    a = fb.analyze({'flips': [{'amplitude': g, 'period': 2 ** i} for i, g in enumerate(FLIPS)]})
    d = a['delta_k']
    ok = abs(d[0] - 4.7514462) < 1e-6 and abs(d[2] - 4.6682422) < 1e-6 and abs(a['g_inf_aitken'] - C_INF) < 2e-6
    ok = ok and abs(a['g_inf_delta'] - C_INF) < 2e-6 and a['delta_err'][2] < 0 < a['delta_err'][0]
    r = fb.rho(FLIPS, MERGES, C_INF)
    ok = ok and abs(r['rho'][0] - 0.9018) < 1e-3 and abs(r['rho'][1] - 0.8751) < 1e-3 and abs(r['rho'][2] - 0.8774) < 1e-3
    lw = fb.laws(FLIPS, MERGES)
    ok = ok and len(lw['rho']) == 3 and abs(lw['rho_minus_inf'][2] - (lw['rho'][2] - fb.RHO_INF)) < 1e-15
    comb = fb.combine({'flips': [{'period': 1, 'amplitude': 3.0}, {'period': 2, 'amplitude': FLIPS[1]}]},
                      {'periods': [1, 2, 4, 8], 'flips': FLIPS[:4]})
    ok = ok and [f['period'] for f in comb['flips']] == [1, 2, 4, 8] and abs(comb['delta_ratios'][0] - d[0]) < 1e-12
    md = fb.markdown_table('logistic', a, MERGES)
    ok = ok and '| 2->1 |' in md and '3.67857351043' in md
    return _report('feigenbaum numbers', ok, f'delta_k {d[0]:.5f} {d[2]:.5f}, g_inf {a["g_inf_aitken"]:.9f}, rho {[round(x, 4) for x in r["rho"]]}')


def run_report():
    return check_numbers()
