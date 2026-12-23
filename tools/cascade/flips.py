"""Flip locators on return samples: where the period-p cycle loses stability (multiplier -1) and the 2p-cycle is born.

Three methods, all on the provider interface of samples.py, so a pipeline solve job and an analytic map are interchangeable:

  multiplier / flip_from_multiplier   Near an attracting p-cycle the samples x_{pn+j} approach it along the slow Floquet
      direction, so the differences d_n = x_{p(n+1)+j} - x_{pn+j} obey d_{n+1} = M_j d_n, with M_j similar to DP^p at that
      cycle point. M_j is a least-squares (DMD) fit of the difference sequence (Schmid 2010, J. Fluid Mech. 656:5); the flip
      is the root of mu(A) = -1 of the slow multiplier, a quadratic fit below the flip (Guckenheimer and Holmes 1983,
      sec. 3.5; Feigenbaum 1978, J. Stat. Phys. 19:25).
  flip_by_splitting   Just past the flip the 2p-cycle's half-period splitting d obeys d^2 = A (c - c_k) + B (c - c_k)^2
      (the normal form of a supercritical flip, Guckenheimer and Holmes sec. 3.5): extrapolate d^2 to zero from converged
      2p-cycles (Grossmann and Thomae 1977 for the same square-root law of the logistic cascade).
  bisect_flip   Bisection on a callable giving the slow multiplier of the p-cycle (for cycles inside a periodic window,
      where flip_cascade, which starts from period 1, does not follow the cascade; use the native `forced_orbit` for it).
  extend_cascade   Continue a cascade past the levels the native flip_cascade returned: predict the next flip by the last
      gap over delta (Feigenbaum 1978), measure mu(A) below it and refine.
The native `flip_cascade`, `poincare_cascade` and `forced_orbit` operations are the primary instruments; these are the
sample-based cross-checks and the continuation.
"""
import numpy as np

from classify import cycle_residual, splitting
from samples import samples, wrap

DELTA = 4.669201609102990


def multiplier(v, p, angles=()):
    """(slow multiplier nearest -1, spread over cycle phases, phases used, eigenvalues at phase 0) from a transient record."""
    x = np.asarray(v, float)
    x = x[:, None] if x.ndim == 1 else x
    scale = float(np.max(x.std(0))) + 1e-300
    slows, evs = [], []
    for j in range(p):
        d = np.diff(x[j::p], axis=0)
        for a in angles:
            d[:, a] = np.remainder(d[:, a] + np.pi, 2 * np.pi) - np.pi
        nd = np.linalg.norm(d, axis=1)
        ok = (nd < 1e-3 * scale) & (nd > 1e-9 * scale)
        idx = np.where(ok[:-1] & ok[1:])[0]
        if len(idx) < 6:
            continue
        D0, D1 = (d[idx] / nd[idx, None]).T, (d[idx + 1] / nd[idx, None]).T
        sv = np.linalg.svd(D0, compute_uv=False)
        if sv[-1] > 1e-4 * sv[0]:
            ev = np.linalg.eigvals(D1 @ np.linalg.pinv(D0))
        else:
            u = np.linalg.svd(D0)[0][:, 0]
            ev = np.array([np.median((u @ D1) / (u @ D0))])
        if np.max(np.abs(np.imag(ev))) > 1e-9:
            slows.append(float(np.real(ev[0])))
        else:
            ev = np.real(ev)
            slows.append(float(ev[np.argmin(np.abs(ev + 1))]))
        evs.append(ev)
    if not slows:
        return None, None, 0, []
    return float(np.median(slows)), float(np.std(slows)), len(slows), [complex(e) for e in evs[0]]


def probe_multiplier(provider, a, p, iters=700, start=None):
    n = iters * p + 50 * p
    v = wrap(provider.run(a, n, start), provider.angles)
    tail = v[-4 * p:]
    periodic = bool(np.max(np.abs(tail[p:] - tail[:-p])) < 1e-6)
    mu, sd, pairs, ev = multiplier(v, p, provider.angles)
    return {'amp': float(a), 'period': p, 'mu': mu, 'spread': sd, 'pairs': pairs, 'periodic_p': periodic}


def mu_root(rows):
    """Root of mu(A) = -1 by a quadratic fit through the probes with mu in (-1, -0.3) (those below -0.8 if there are three)."""
    good = sorted([r for r in rows if r['mu'] is not None and r['periodic_p'] and -1 < r['mu'] < -0.3], key=lambda r: r['mu'])
    use = [r for r in good if r['mu'] < -0.8] or good
    if len(use) < 3:
        use = good[:4]
    if len(use) < 2:
        return None, None, 0
    A, M = np.array([r['amp'] for r in use]), np.array([r['mu'] for r in use])
    c = np.polyfit(A - A.mean(), M + 1, 2 if len(use) >= 3 else 1)
    rts = [r.real + A.mean() for r in np.roots(c) if abs(r.imag) < 1e-14]
    near = min(rts, key=lambda r: abs(r - A[np.argmin(M)])) if rts else None
    return near, float(np.max(np.abs(np.polyval(c, A - A.mean()) - (M + 1)))), len(use)


def flip_from_multiplier(provider, p, amps, iters=700, start=None):
    """Flip of the p-cycle from probes at the given amplitudes (below the flip): dict(flip, residual, points, rows)."""
    rows = [probe_multiplier(provider, a, p, iters, start) for a in amps]
    r, res, n = mu_root(rows)
    return {'flip': r, 'residual': res, 'points': n, 'rows': rows}


def extend_cascade(provider, flips, periods, levels, delta_guess=DELTA, start=None, iters=700, log=print):
    """Add `levels` flips after the known ones (lists of parameters and periods). Stage 1 probes 0.55-0.8 of the predicted
    gap, stage 2 refits with probes closer to the root. Returns (flips, periods, fits)."""
    g, per, fits, x0 = list(flips), list(periods), [], start
    sign = 1 if g[-1] > g[0] else -1
    for _ in range(levels):
        p = 2 * per[-1]
        gap = (g[-1] - g[-2]) / delta_guess
        rows = [probe_multiplier(provider, g[-1] + gap * f, p, iters, x0) for f in (0.55, 0.7, 0.8)]
        r1 = mu_root(rows)[0]
        if r1 is None or not (0 < (r1 - g[-1]) * sign < 2 * abs(gap)):
            log('stage 1 failed', r1)
            break
        d = r1 - g[-1]
        rows += [probe_multiplier(provider, g[-1] + d * f, p, iters, x0) for f in (0.88, 0.93, 0.96, 0.98)]
        r2, res, n = mu_root(rows)
        log(f'flip of period {p}: {r2:.13g} (stage 1 {r1:.13g}) residual {res:.1e} on {n} points')
        fits.append({'period': p, 'flip': r2, 'stage1': r1, 'residual': res, 'points': n})
        g.append(r2)
        per.append(p)
        x0 = provider.run(r2 + 0.2 * (r2 - g[-2]) / DELTA, 400 * p, x0)[-1].tolist()   # a point of the doubled orbit
    return g, per, fits


def _fit_zero(c, d2, deg):
    use = slice(0, min(len(c), deg + 3)) if deg == 1 else slice(None)
    o = np.argsort(d2)
    cc, dd = c[o][use], d2[o][use]
    co = np.polyfit(cc - cc[0], dd, deg)
    r = np.roots(co)
    r = r[np.isreal(r)].real + cc[0]
    return float(r[np.argmin(np.abs(r - cc[0]))])


def flip_by_splitting(provider, coord, p, guess, step, sign, nret=None, npts=12, lo=-0.4, hi=0.6, minok=4, dfloor=1e-7):
    """Flip p -> 2p near guess: probe guess + sign * step * [lo, hi], keep converged 2p-cycles (splitting well above the
    residual, no 4p splitting yet), extrapolate d^2 to zero with polynomial degree 1, 2, 3 (the spread of the three
    estimates is the uncertainty). Returns dict(c, fits, spread, used, ...) or dict(fail=True, pts)."""
    nret = nret or max(3000, 400 * p)
    pts = []
    for c in guess + sign * step * np.linspace(lo, hi, npts):
        x = samples(provider, c, nret // 2, nret // 2)[:, coord]
        pts.append({'c': float(c), 'd': splitting(x, p), 'd4': splitting(x, 2 * p), 'res': cycle_residual(x, p)})
    ok = [q for q in pts if q['d'] > max(1e2 * q['res'], dfloor) and q['d4'] < 1e-2 * q['d'] and q['res'] < 1e-5]
    if len(ok) < minok:
        return {'fail': True, 'p': p, 'pts': pts}
    c, d2 = np.array([q['c'] for q in ok]), np.array([q['d'] ** 2 for q in ok])
    est = {deg: _fit_zero(c, d2, deg) for deg in (1, 2, 3) if len(ok) > deg + 1}
    ck = est.get(2, est.get(1))
    return {'p': p, 'c': ck, 'fits': est, 'spread': float(np.ptp(list(est.values()))), 'used': len(ok), 'nret': nret, 'pts': pts}


def bisect_flip(mu_of, lo, hi, tol=2e-9):
    """Root of mu(a) = -1 between lo (attracting, mu > -1) and hi (mu < -1) for a callable mu_of(a) -> (mu, state) or
    (None, None) when the cycle is lost (counted as past the flip)."""
    state = None
    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        mu, st = mu_of(mid)
        if mu is None or mu < -1:
            hi = mid
        else:
            lo, state = mid, st
    return 0.5 * (lo + hi), state
