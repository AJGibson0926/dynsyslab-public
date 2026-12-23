"""Classification of return-sample records: periodic orbit, or n-band chaos; gaps between bands.

Past the Feigenbaum point the attractor of a period-doubling cascade is 2^k bands that the return map permutes cyclically,
so the residue classes (sample index mod n) of a record lie in disjoint sets while n <= the band count, and the classes r and
r + n/2 touch at the band merge n -> n/2 (Grossmann and Thomae 1977, Z. Naturforsch. 32a:1353; Lorenz 1980, Ann. N.Y. Acad.
Sci. 357:282; Misiurewicz 1981 for the exact merge). Two tests of "disjoint":
  hull    - the bounding boxes of the classes are pairwise disjoint in some coordinate (1-D returns; Feigenbaum 1978 style
            band counting as in flip-spectrum/bands);
  mixing  - the fraction of points whose nearest neighbour (standardized state) lies in another class is below `thr`;
            robust for bands whose bounding boxes overlap (Kennel, Brown and Abarbanel 1992 use the same neighbour idea).
The gaps are the quantities that extrapolate to zero at a merge: `merge_gap` (1-D hulls) and `sibling_gap` / `gap2d`
(nearest distances of classes r and r + n/2 in the full state, k-d tree: Bentley 1975).
"""
import numpy as np
from scipy.spatial import cKDTree

from samples import wrap


def _cols(x):
    x = np.asarray(x, float)
    return x[:, None] if x.ndim == 1 else x


def periodic_period(x, ptol=1e-7, maxp=256):
    """Smallest p with |x_{n+p} - x_n| < ptol on the record (None if there is none)."""
    x = _cols(x)
    for p in range(1, maxp + 1):
        if len(x) > 2 * p and np.max(np.abs(x[p:] - x[:-p])) < ptol:
            return p
    return None


def disjoint_hulls(x, n):
    """True when the bounding boxes of the n residue classes are pairwise disjoint in some coordinate."""
    boxes = [(x[r::n].min(0), x[r::n].max(0)) for r in range(n)]
    return all(any(boxes[i][1][c] < boxes[j][0][c] or boxes[j][1][c] < boxes[i][0][c] for c in range(x.shape[1]))
               for i in range(n) for j in range(i + 1, n))


def mixing(x, n):
    """Fraction of points whose nearest neighbour lies in another residue class mod n (0 for n disjoint cyclic bands)."""
    z = (x - x.mean(0)) / (x.std(0) + 1e-300)
    nb = cKDTree(z).query(z, k=2)[1][:, 1]
    return float(np.mean((np.arange(len(z)) % n) != (nb % n)))


def classify(x, angles=(), ptol=1e-7, maxp=256, method='hull', thr=1e-3, p0=1, nmax=256):
    """{'kind': 'periodic', 'period': p} or {'kind': 'chaotic', 'bands': n}: n the largest p0 * 2^j whose test passes.
    method 'hull' or 'mixing' (see the module docstring); p0 > 1 for cascades that start from a period-p0 cycle."""
    x = wrap(_cols(x), angles)
    p = periodic_period(x, ptol, maxp)
    if p:
        return {'kind': 'periodic', 'period': p}
    best, n, mix = 1, 2, {}
    if p0 > 1:
        if not disjoint_hulls(x, p0):
            return {'kind': 'chaotic', 'bands': 1}
        best, n = p0, 2 * p0
    while n <= nmax and len(x) >= (8 if method == 'hull' else 16) * n:
        if method == 'hull':
            ok = disjoint_hulls(x, n)
        else:
            mix[n] = mixing(x, n)
            ok = mix[n] < thr
        if not ok:
            break
        best, n = n, 2 * n
    out = {'kind': 'chaotic', 'bands': best}
    if mix:
        out['mixing'] = mix
    return out


def merge_gap(x, n):
    """1-D: smallest gap between the hulls of classes r and r + n/2 (closes at the merge n -> n/2), and the smallest gap
    between adjacent hulls."""
    x = np.asarray(x, float).ravel()
    h = [(x[r::n].min(), x[r::n].max()) for r in range(n)]
    pair = [max(h[r + n // 2][0] - h[r][1], h[r][0] - h[r + n // 2][1]) for r in range(n // 2)]
    hs = sorted(h)
    return min(pair), min(hs[j + 1][0] - hs[j][1] for j in range(n - 1))


def sibling_gap(x, n, angles=(), scale=None):
    """Smallest distance between classes r and r + n/2 of an n-band record in the full state (optionally divided by a
    fixed `scale`, else raw units). Valid below the merge, where the bands are visited cyclically."""
    x = wrap(_cols(x), angles)
    if scale is not None:
        x = x / np.asarray(scale, float)
    best = np.inf
    for r in range(n // 2):
        best = min(best, float(cKDTree(x[r + n // 2::n]).query(x[r::n], k=1)[0].min()))
    return best


def bands_by_gap(x, nmax=64, thr=1e-3):
    """Largest power of two n whose sibling gaps (standardized state) all exceed thr."""
    x = _cols(x)
    z = x / (x.std(0) + 1e-300)
    best, n = 1, 2
    while n <= nmax and len(z) // n > 200 and sibling_gap(z, n) > thr:
        best, n = n, 2 * n
    return best


def splitting(x, p):
    """Period-2p splitting: max |x_{n+p} - x_n| over the last 2p returns (the half-period difference of a 2p-cycle)."""
    x = _cols(x)
    return float(np.max(np.abs(x[-2 * p:][p:] - x[-2 * p:][:p])))


def cycle_residual(x, p):
    """Periodicity residual |x_{n+2p} - x_n| over the last 4p returns (small when a 2p-cycle has converged)."""
    x = _cols(x)
    return float(np.max(np.abs(x[-4 * p:][2 * p:] - x[-4 * p:][:2 * p])))
