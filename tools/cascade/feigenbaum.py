"""Feigenbaum numbers of a cascade: flip ratios, accumulation point, merge ratios rho, corrections (pure functions).

Input is any cascade result (flip_cascade, poincare_cascade, map_cascade; see pipeline.flip_values) or lists of numbers.
  delta_k = (g_k - g_{k-1})/(g_{k+1} - g_k)           flip ratio around flip k; limit 4.669201609... (Feigenbaum 1978,
                                                       J. Stat. Phys. 19:25; 1979, 21:669; Briggs 1991, Math. Comp. 57:435)
  g_inf by Aitken's delta-squared on the last three flips (Aitken 1926) and by the geometric tail g_L + (g_L - g_{L-1})/(delta-1)
  alpha from the splitting ratios (Feigenbaum 1979); 2.5029078750958928
  rho_k = (m_k - g_inf)/(g_inf - g_{k+1})              band-merge ratio; 0.876943 for the logistic map (Grossmann and
                                                       Thomae 1977; Lorenz 1980, Ann. N.Y. Acad. Sci. 357:282)
  laws: e_F(k) = D_k delta^k / C_F - 1,  D_k = g_k - g_inf,  C_F = D_{L-1} delta^{L-1}: the corrections to geometric scaling
        of the flips; r_M(k) = -(m_k - g_inf) delta^(k+1) / C_F; and the curvature-only prediction
        rho_k - rho_inf ~ -rho (1 + rho) e_F(k+1). The native `cascade_corrections` fits the two correction laws against the
        crossover curve; this reports the finite-level tabulation of the same quantities.
"""
import json

import numpy as np

from pipeline import flip_values

DELTA = 4.669201609102990
ALPHA = 2.502907875095893
RHO_INF = 0.876943


def deltas(g):
    return [float((g[k] - g[k - 1]) / (g[k + 1] - g[k])) for k in range(1, len(g) - 1)]


def aitken(g):
    """Aitken accumulation points from consecutive triples of flips."""
    out = []
    for k in range(2, len(g)):
        d1, d2 = g[k - 1] - g[k - 2], g[k] - g[k - 1]
        out.append(float(g[k] - d2 * d2 / (d2 - d1)))
    return out


def geometric_tail(g, delta=DELTA):
    return float(g[-1] + (g[-1] - g[-2]) / (delta - 1))


def analyze(result, delta=DELTA):
    """Numbers of one cascade result: flips, delta_k and its error, ratio of corrections, Aitken and geometric g_inf,
    alpha (max/min splitting ratios if present), determinant of the first flip (per-period area contraction b)."""
    g = np.array(flip_values(result))
    d = deltas(g)
    e = [x - delta for x in d]
    ait = aitken(g)
    gd = geometric_tail(g, delta)
    flips = result.get('flips', []) if isinstance(result, dict) else []
    det1 = flips[0].get('determinant') if flips and isinstance(flips[0], dict) else None
    return {'periods': [int(f['period']) for f in flips if 'period' in f], 'flips': g.tolist(), 'delta_k': d,
            'delta_k_index': list(range(2, len(g))), 'delta_err': e,
            'correction_ratio': [e[i + 1] / e[i] for i in range(len(e) - 1) if e[i]],
            'aitken': ait, 'g_inf_aitken': ait[-1] if ait else None, 'g_inf_delta': gd,
            'g_inf_spread': abs(ait[-1] - gd) if ait else None,
            'alpha_max_ratios': result.get('splitting_max_ratios', []) if isinstance(result, dict) else [],
            'alpha_min_ratios': result.get('splitting_min_ratios', []) if isinstance(result, dict) else [],
            'b_per_period': det1, 'steps_per_period': result.get('steps_per_period') if isinstance(result, dict) else None}


def merge_values(merges):
    """Merge parameters from a map_cascade/poincare list of dicts, a {n: {'m': ...}} dict, or numbers."""
    if isinstance(merges, dict):
        merges = [v for _, v in sorted(merges.items(), key=lambda t: int(t[0])) if isinstance(v, dict) and 'm' in v] or list(merges.values())
    out = []
    for m in merges:
        out.append(float(m['m'] if isinstance(m, dict) and 'm' in m else m['parameter'] if isinstance(m, dict) else m))
    return out


def rho(flips, merges, g_inf=None):
    """rho_k for merge k = 1, 2, ... (2^k bands -> 2^(k-1)), flips[0] the 1 -> 2 flip: (m_k - g_inf)/(g_inf - flips[k])."""
    g = list(flips)
    gi = g_inf if g_inf is not None else aitken(g)[-1]
    m = merge_values(merges)
    return {'g_inf': gi, 'rho': [float((m[k - 1] - gi) / (gi - g[k])) for k in range(1, len(m) + 1) if k < len(g)]}


def laws(flips, merges, delta=DELTA, rho_inf=RHO_INF):
    """Finite-level corrections e_F(k), r_M(k), rho_k - rho_inf and the curvature-only prediction (see the docstring)."""
    c, m = np.array(flips, float), np.array(merge_values(merges), float)
    g_inf = c[-1] + (c[-1] - c[-2]) / (delta - 1)
    k = np.arange(1, len(c) + 1)
    u = (c - g_inf) * delta ** k
    CF = u[-2]
    eF = u / CF - 1
    km = np.arange(1, len(m) + 1)
    km = km[km < len(c)]
    r = (m[km - 1] - g_inf) / (g_inf - c[km])
    return {'g_inf': float(g_inf), 'e_F': eF[:-2].tolist(), 'rho': r.tolist(), 'rho_minus_inf': (r - rho_inf).tolist(),
            'r_M': (-(m[km - 1] - g_inf) * delta ** (km + 1) / CF).tolist(),
            'curvature_prediction': [float(-rho_inf * (1 + rho_inf) * eF[j]) for j in km]}


def combine(gate, extension, scale=1.0):
    """One cascade in flip_cascade's format from a gate result (may be None) and an extension {'periods','flips'} (as
    flips.extend_cascade returns): levels the gate has are kept, the others come from the extension, sorted by period."""
    flips = [dict(f, source='flip_cascade') for f in (gate or {}).get('flips', [])]
    have = {int(f['period']) for f in flips}
    for p, a in zip(extension['periods'], extension['flips']):
        if p not in have:
            flips.append({'period': p, 'amplitude': a / scale, 'source': 'sample-based extension'})
    flips.sort(key=lambda f: f['period'])
    amps = [f['amplitude'] for f in flips]
    res = dict(gate or {}, flips=flips, schema='dynsyslab.flip-cascade/v1+extension')
    res['delta_ratios'] = deltas(amps)
    return res


def markdown_table(name, a, merges=None, equation=''):
    """Markdown block of one analysis (levels, delta_k, corrections, merges) as in the survey tables."""
    L = [f'### {name}', '']
    if equation:
        L += [equation, '']
    L += ['| k | period | g_k | delta_k | delta_k - delta | ratio of corrections |', '|---|---|---|---|---|---|']
    for i, g in enumerate(a['flips']):
        dk = a['delta_k'][i - 1] if 1 <= i <= len(a['delta_k']) else None
        er = a['delta_err'][i - 1] if dk is not None else None
        cr = a['correction_ratio'][i - 2] if 2 <= i <= len(a['correction_ratio']) + 1 else None
        per = a['periods'][i] if i < len(a['periods']) else 2 ** i
        f = lambda x, s: (s % x) if x is not None else ''
        L.append(f"| {i + 1} | {per} | {g:.13g} | {f(dk, '%.6f')} | {f(er, '%+.2e')} | {f(cr, '%.3f')} |")
    L += ['', f"g_inf (Aitken) {a['g_inf_aitken']:.12g}; geometric tail differs by {a['g_inf_spread']:.1e}", '']
    if merges:
        r = rho(a['flips'], merges, a['g_inf_aitken'])
        L += ['| merge | m_k | rho_k |', '|---|---|---|']
        for k, (mm, rr) in enumerate(zip(merge_values(merges), r['rho']), start=1):
            L.append(f'| {2 ** k}->{2 ** (k - 1)} | {mm:.12g} | {rr:.4f} |')
        L.append('')
    return '\n'.join(L)


def load(path):
    with open(path, encoding='utf-8-sig') as f:
        return json.load(f)
