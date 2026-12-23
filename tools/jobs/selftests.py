"""Self tests of the registered tools that have no `--selftest` of their own (py -3.12 tools/jobs/selftests.py NAME | --all | --list).

Each test imports the tool read-only (no file of the tool is touched), checks it against a value known in closed form or
in the literature, and prints `PASS name: detail` or `FAIL name: detail`. run_tool.py runs the matching test for a tool whose
spec has `"selftest_cmd"`. Tools with their own `--selftest` (hr_check, hr_certify_kcov, hr_universal_family, hr_exponent_scan,
hr_profile_stats, weighted_transfer) are not repeated here. Every test runs in well under a minute.
"""
import math
import os
import sys
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
for sub in ('hr', 'two_koopman', 'param_operator'):
    sys.path.insert(0, os.path.join(REPO, 'tools', sub))


def parameter_profile():
    import parameter_profile as pp
    nm = pp.normalize('quadratic', kmax=8)
    lam, _ = pp.lyapunov('quadratic', np.array([2.0, 1.2]), 2000, 40000)
    q = pp.detect_period('quadratic', np.array([1.76]), pp.lyapunov('quadratic', np.array([1.76]), 3000, 10)[1], 8)
    ok = abs(nm['mu_inf'] - 1.4011551890920) < 1e-6 and abs(lam[0] - math.log(2)) < 0.02 and lam[1] < 0 and int(q[0]) == 3
    return ok, f"mu_inf={nm['mu_inf']:.10f} lambda(2)={lam[0]:.4f} lambda(1.2)={lam[1]:.3f} period at 1.76 = {int(q[0])}"


def window_census():
    import window_census as wc
    wins = wc.census([3], 1.70, 1.80, log=lambda s: None)
    ok = len(wins) == 1 and abs(wins[0][1] - 1.7548776662466927) < 1e-9 and abs(wins[0][2] - 1.75) < 1e-6 and abs(wins[0][3] - 1.7685) < 2e-3
    s = wc.summarize(wins, 1.70, 1.80)
    ok = ok and abs(s['regular_fraction_of_range'] - (wins[0][3] - wins[0][2]) / 0.1) < 1e-12
    return ok, f"period-3 window {wins[0][2]:.6f} .. {wins[0][3]:.6f}, superstable {wins[0][1]:.10f}"


def renormalizability():
    import renormalizability as rn
    r = rn.renormalizable(np.array([1.45, 1.8]), [2, 4], T=6000)
    ok = bool(r[2][0]) and not bool(r[2][1])        # two bands at 1.45, one band at 1.8
    return ok, f"period-2 renormalizable at 1.45: {bool(r[2][0])}, at 1.8: {bool(r[2][1])}"


def branch_free_set():
    import branch_free_set as bf
    out = bf.run(a=1.9, b=0.002, kmax=5, n=40000, horizon=12)
    ok = len(out) == 3 and all(len(r) == 4 and r[1] >= 1 for r in out)
    return ok, f"rows {out}"


def two_koopman_unimodal():
    import unimodal_inner_spectrum as uis
    lo, hi = uis.attractor_hull('quadratic', 2.0)
    M = uis.ulam('quadratic', 2.0, lo - 1e-9, hi + 1e-9, 128, (1.0,))[1.0]
    rows = np.asarray(M.sum(axis=1)).ravel()
    ev, _ = uis.leading(M, 6)
    m, idx, err = uis.peripheral(np.array([1, -1 + 0.01, 0.3]))
    ok = abs(hi - 1.0) < 1e-3 and abs(lo + 1.0) < 1e-3 and abs(abs(ev[0]) - 1.0) < 1e-3 and np.all(rows <= 1 + 1e-9) and rows.mean() > 0.995 and m == 2
    return ok, f"hull [{lo:.4f}, {hi:.4f}], leading eigenvalue {abs(ev[0]):.6f}, band count of a synthetic spectrum {m}"


def inner_flip_spectra():
    import inner_flip_spectra as ifs
    d = ifs.DELTA
    A = [3.0 - 2.0 * d ** -k for k in range(6)]
    ok = abs(ifs.aitken_inf(A, 2) - 3.0) < 1e-12 and abs(ifs.aitken_inf(A, 3) - 3.0) < 1e-12
    return ok, f"A_inf from a geometric tail {ifs.aitken_inf(A, 2):.14f}"


def param_operator():
    import param_operator as po
    lam, se, sd = po.lyapunov(2.0, 20000, 32)
    roots = po.landing_roots(2, 1, 1.50, 1.60)          # f^(P+1+m)(0) = f^(P+1)(0) with P = 2, m = 1
    ok = abs(lam - math.log(2)) < 0.03 and len(roots) >= 1 and all(abs(float(po.landing_defect(r, 2, 1))) < 1e-9 for r in roots)
    return ok, f"lambda(2)={lam:.4f}, {len(roots)} landing roots in (1.5, 1.6)"


TESTS = {'hr_parameter_profile': parameter_profile, 'hr_window_census': window_census, 'hr_renormalizability': renormalizability,
         'hr_branch_free_set': branch_free_set, 'two_koopman_unimodal': two_koopman_unimodal,
         'inner_flip_spectra': inner_flip_spectra, 'param_operator': param_operator}


def run(name):
    t0 = time.time()
    try:
        ok, detail = TESTS[name]()
    except Exception as e:           # a crash is a failure, with the message
        ok, detail = False, f'{type(e).__name__}: {e}'
    print(f"{'PASS' if ok else 'FAIL'} {name}: {detail} ({time.time() - t0:.1f}s)", flush=True)
    return ok


def main(argv):
    if not argv or argv[0] in ('-h', '--help', '--list'):
        print(__doc__)
        print('tests:', ', '.join(TESTS))
        return 0
    names = list(TESTS) if argv[0] == '--all' else argv
    bad = [n for n in names if n not in TESTS]
    if bad:
        print('unknown test', bad, file=sys.stderr)
        return 2
    results = [run(n) for n in names]
    return 0 if all(results) else 1


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
