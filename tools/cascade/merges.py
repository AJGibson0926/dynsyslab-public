"""Band-merge locators on return samples: where 2^k bands merge into 2^(k-1), past the accumulation point c_inf.

Two sample-based methods on the provider interface of samples.py (the compiled `band_merges`, `poincare_cascade` merges and
`map_cascade` locate the merge exactly as a tangency / Misiurewicz point and are the primary instruments; these are the
independent checks):

  merge_by_bands   Bisection of the band count of long records (classify.classify), with the sibling gap as a check. The
      bracket for merge n -> n/2 is [c_inf + 0.3 gap, previous merge] with gap = |c_inf - c_{k+1}|; a record that is periodic
      (a window) is decided by probes just beside it.
  merge_by_gap     The gap between the classes r and r + n/2 closes linearly at the merge; the root of a robust (outlier
      rejecting) polynomial fit of the gap against the parameter over the n-band side gives m, in two passes (coarse window
      0.55-1.35 gap from c_inf, then just inside the merge).
Both report rho_k = (m_k - c_inf)/(c_inf - c_{k+1}), the ratio that is 0.876943 for the logistic map (Lorenz 1980;
Grossmann and Thomae 1977; Feigenbaum 1978 for the cascade).
"""
import numpy as np

from classify import classify, merge_gap, sibling_gap
from samples import samples


def count(provider, a, n, settle, keep, method='hull', p0=1):
    """Band count at parameter a for an n-band probe: ('p', period) for a periodic record, else the band number."""
    s = samples(provider, a, keep * max(1, n // 4), settle)
    c = classify(s, provider.angles, ptol=1e-6, method=method, p0=p0)
    if c['kind'] == 'periodic':
        return ('p', c['period']), None
    gap = sibling_gap(s, n, provider.angles) if c['bands'] >= n else None
    return c['bands'], gap


def merge_by_bands(provider, flips, c_inf, levels, settle=2000, keep=20000, rel_tol=2e-3, method='hull', p0=1, hi_first=None,
                   log=print):
    """Merges n -> n/2 for n in levels (powers of two: 2, 4, ...); flips[0] is the 1 -> 2 flip. Returns {n: {...}}."""
    sign = 1 if flips[-1] > flips[0] else -1
    out, prev = {}, None
    bands = lambda a, n: count(provider, a, n, settle, keep, method, p0)[0]
    for n in levels:
        k = n.bit_length() - 1
        gap = abs(c_inf - flips[k])
        lo, hi = c_inf + sign * 0.3 * gap, prev if prev is not None else (hi_first or c_inf + sign * 1.6 * gap)
        tol = rel_tol * gap
        clo = bands(lo, n)
        if isinstance(clo, tuple) or clo < n:
            lo = c_inf + sign * 0.15 * gap
            clo = bands(lo, n)
        chi = bands(hi, n) if prev is None and hi_first is None else n // 2
        if isinstance(clo, tuple) or clo < n or (not isinstance(chi, tuple) and chi >= n):
            log(f'merge {n}: bracket failed ({clo}, {chi})')
            out[n] = {'failed': True, 'lo': lo, 'hi': hi}
            prev = None
            continue
        while abs(hi - lo) > tol:
            mid = 0.5 * (lo + hi)
            c = bands(mid, n)
            if isinstance(c, tuple):                       # a window: decide by probes just beside it
                c = bands(mid + 0.11 * (hi - lo), n)
                if isinstance(c, tuple):
                    c = bands(mid - 0.11 * (hi - lo), n)
                if isinstance(c, tuple):
                    c = n
            lo, hi = (mid, hi) if c >= n else (lo, mid)
        m = 0.5 * (lo + hi)
        out[n] = {'m': m, 'bracket': [lo, hi], 'rho': (m - c_inf) / (c_inf - flips[k]), 'flip_paired': flips[k]}
        log(f"merge {n}->{n // 2}: m={m:.12g} rho={out[n]['rho']:.5f}")
        prev = m
    return out


def _fit_root(c, g, deg):
    c0 = c[np.argmin(g)]
    co = np.polyfit(c - c0, g, deg)
    r = np.roots(co)
    r = r[np.isreal(r)].real + c0
    return float(r[np.argmin(np.abs(r - c0))]), g - np.polyval(co, c - c0)


def robust_root(c, g, deg, rounds=3, kappa=6.0):
    """Root of the degree-deg fit of the gap g(c), refitting without points further than kappa * median |residual|."""
    c, g = np.asarray(c, float), np.asarray(g, float)
    for _ in range(rounds):
        if len(c) <= deg + 1:
            break
        r, res = _fit_root(c, g, deg)
        keep = np.abs(res) < kappa * (np.median(np.abs(res)) + 1e-15)
        if keep.all():
            break
        c, g = c[keep], g[keep]
    if len(c) <= deg + 1:
        return None, len(c)
    return _fit_root(c, g, deg)[0], len(c)


def merge_by_gap(provider, coord, c_inf, flips, j, p0=1, nret=20000, npts=18, method='hull', log=print):
    """Merge j (n = p0 2^j bands -> n/2) from the 1-D hull gap of return coordinate `coord`; flips are 0-based
    (flips[j] = c_{j+1}). Returns dict(m, m_lin, m_quad, rho, bracket)."""
    n = p0 * 2 ** j
    sign = 1 if flips[-1] > flips[0] else -1
    W = abs(c_inf - flips[j])
    window, res = [0.55, 1.35], {'bands': n, 'j': j}
    for stage in range(2):
        pts = []
        for c in c_inf + sign * W * np.linspace(*window, npts):
            x = samples(provider, c, nret, max(200, nret // 20))
            cl = classify(x[:, coord:coord + 1] if x.ndim > 1 else x, provider.angles, ptol=1e-6, method=method, p0=p0)
            pts.append({'c': float(c), 'cls': cl, 'gap': float(merge_gap(x[:, coord] if x.ndim > 1 else x, n)[0])})
        good = sorted([q for q in pts if q['cls']['kind'] == 'chaotic' and q['cls']['bands'] >= n and q['gap'] > 0],
                      key=lambda q: sign * q['c'])
        if len(good) < 4:
            res['fail'] = stage
            return res
        near = good[-8:]
        m1, u1 = robust_root([q['c'] for q in near], [q['gap'] for q in near], 1)
        m2, u2 = robust_root([q['c'] for q in good[-12:]], [q['gap'] for q in good[-12:]], 2)
        m = m1 if m1 is not None else m2
        merged = [q for q in pts if q['cls']['kind'] == 'chaotic' and q['cls']['bands'] < n and sign * q['c'] > sign * near[-1]['c']]
        res.update(m=m, m_lin=m1, m_quad=m2, used_lin=u1, used_quad=u2, last_nband=near[-1]['c'],
                   first_merged=merged[0]['c'] if merged else None)
        f = abs(m - c_inf) / W
        window = [f - 0.08, f + 0.01]
    res['rho'] = abs(res['m'] - c_inf) / W
    log(f"merge {n}->{n // 2}: m={res['m']:.10g} (lin) rho={res['rho']:.5f}")
    return res
