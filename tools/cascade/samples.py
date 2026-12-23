"""Return-sample providers: the one interface between the locators and a system.

A provider answers `run(a, n, start=None) -> (n, d) array` of consecutive return samples at parameter a (the stroboscopic
samples of a driven system, the Poincare returns of an autonomous flow, or the iterates of a map), and has `.start` and
`.angles`. The locators (flips.py, merges.py, classify.py) see nothing else, so the same code serves a pipeline solve job and
the analytic maps used by the selftests.

  Forced   - `dynsyslab-cli run` solve job, output_step = forcing period (stroboscopic map P; Poincare 1890s, Holmes 1979).
  Section  - autonomous flow: the states where the section function crosses from > 0 to <= 0, located by an m-point
             Lagrange interpolation in time (error O(dt^m)) on the solve job's uniform samples (Henon 1982 gives the exact
             step; the native `poincare_cascade` uses it and is preferred for flips, this is the sample-based cross-check).
No system is defined here: every system is a dynsys-library id with parameters (the selftests use a recurrence fixture in
checks.py as a stand-in for pipeline samples, not as a model).
"""
import numpy as np

from pipeline import TWO_PI, run_solve, solve_job

CHUNK_SAMPLES = 400_000


class Forced:
    """Stroboscopic samples of a driven system by pipeline solve jobs; the parameter is the driver amplitude."""

    def __init__(self, name, params, freq, start, angles=(), preset=None, model_period=None, max_step=None,
                 rtol=1e-10, atol=1e-12):
        self.name, self.params, self.freq, self.start, self.angles = name, params, freq, list(start), tuple(angles)
        self.preset, self.T, self.max_step = preset, model_period or 1.0 / freq, max_step
        self.rtol, self.atol = rtol, atol

    def run(self, a, n, start=None):
        drv = {'amplitude': float(a), 'frequency_hz': self.freq, 'phase_rad': 0.0}
        job = solve_job(self.name, self.params, self.start if start is None else start, self.T * n, self.T, drv, self.preset,
                        self.rtol, self.atol, self.max_step, 'cascade-forced')
        return run_solve(job)[1][1:]


def _lag(s, m=6):
    """Lagrange basis on nodes -(m/2-1)..m/2 evaluated at s (array) -> (len(s), m)."""
    nodes = np.arange(-(m // 2 - 1), m // 2 + 1, dtype=float)
    L = np.ones((len(s), m))
    for j, xj in enumerate(nodes):
        for k, xk in enumerate(nodes):
            if k != j:
                L[:, j] *= (s - xk) / (xj - xk)
    return L


def crossings(t, v, g, m=6):
    """States and times where the section function g (samples) goes from > 0 to <= 0, by m-point Lagrange interpolation."""
    h = m // 2
    i = np.nonzero((g[h - 1:-h - 1] > 0) & (g[h:-h] <= 0))[0] + h - 1
    if len(i) == 0:
        return np.zeros((0, v.shape[1])), np.zeros(0)
    off = np.arange(-(h - 1), h + 1)
    G = g[i[:, None] + off]
    lo, hi = np.zeros(len(i)), np.ones(len(i))
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        pos = np.sum(_lag(mid, m) * G, -1) > 0
        lo, hi = np.where(pos, mid, lo), np.where(pos, hi, mid)
    s = 0.5 * (lo + hi)
    return np.einsum('nk,nkd->nd', _lag(s, m), v[i[:, None] + off]), t[i] + s * (t[i + 1] - t[i])


class Section:
    """Returns of an autonomous flow to the plane x[component] = value crossed downward (direction -1) or upward (+1).
    The bifurcation parameter is the system parameter `par`; the solve job is chained in chunks of CHUNK_SAMPLES."""

    def __init__(self, name, base, par, ic, dt, component, value=0.0, direction=-1, tret=None, angles=()):
        self.name, self.base, self.par, self.start, self.dt = name, dict(base), par, list(ic), dt
        self.component, self.value, self.dir, self.tret, self.angles = component, value, direction, tret, tuple(angles)

    def _g(self, v):
        return -self.dir * (v[:, self.component] - self.value)    # + -> - exactly when the component crosses in `dir`

    def run(self, a, n, start=None):
        """The first n returns; the integration time is n * tret (tret = a typical return time, supplied)."""
        p = dict(self.base)
        p[self.par] = float(a)
        stop, chunk = n * self.tret * 1.5, CHUNK_SAMPLES * self.dt
        state, t0, xs, ts = list(self.start if start is None else start), 0.0, [], []
        while t0 < stop - 1e-9:
            span = min(chunk, stop - t0)
            t, v = run_solve(solve_job(self.name, p, state, span, self.dt, None, None, 1e-10, 1e-12, None, 'cascade-flow'))
            X, T = crossings(t, v, self._g(v))
            T = T + t0
            if ts and len(ts[-1]):
                keep = T > ts[-1][-1] + 0.5 * self.dt
                X, T = X[keep], T[keep]
            xs.append(X)
            ts.append(T)
            if t0 + span >= stop - 1e-9:
                break
            state, t0 = list(v[-8]), t0 + t[-8]
        x = np.concatenate(xs)
        return x[:n]


def wrap(v, angles):
    """Angle components moved to the branch centred on their circular mean (record-wise)."""
    v = np.array(v, float)
    for a in angles:
        c = np.arctan2(np.mean(np.sin(v[:, a])), np.mean(np.cos(v[:, a])))
        v[:, a] = c + np.mod(v[:, a] - c + np.pi, TWO_PI) - np.pi
    return v


def samples(provider, a, keep, settle):
    """Records after a transient: run(a, settle + keep)[settle:], angles wrapped, shape (keep, d)."""
    return wrap(provider.run(a, settle + keep)[settle:], provider.angles)
