"""Pipeline access for the cascade tools: request writing and the compiled dynsyslab-cli (no numerics here).

Everything a cascade study needs from the native core goes through two doors:
  * `run_analytic(query)`  - `dynsyslab-cli analytic` (flip_cascade, poincare_cascade, map_cascade, forced_orbit,
                              renormalization_profile, ...); the request builders below write the JSON;
  * `run_solve(job)`       - `dynsyslab-cli run` of a `dynsyslab.compute-job/v1` solve job, returning the archived samples
                              (the archive is written to a private temporary root and removed).
Processes run at BelowNormal priority. The CLI is found from $DYNSYSLAB_CLI, then the repository build, then PATH.

Schemas and operations: docs/architecture/FORCED_PERIODIC_ORBITS.md (flip_cascade, forced_orbit),
docs/architecture/POINCARE_CASCADES.md (poincare_cascade), docs/architecture/MAP_RENORMALIZATION.md (map_cascade).
The algorithms behind them are cited there (Feigenbaum 1978, J. Stat. Phys. 19:25; Guckenheimer and Holmes 1983, sec. 3.5;
Henon 1982, Physica D 5:412 for the section step).
"""
import json
import os
import shutil
import subprocess
import sys
import tempfile

import numpy as np

REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
BELOW_NORMAL = 0x4000 if sys.platform == 'win32' else 0
TWO_PI = 2 * np.pi


def find_cli():
    cand = [os.environ.get('DYNSYSLAB_CLI'),
            os.path.join(REPO, 'build', 'native-suite-fast', 'bin', 'dynsyslab-cli.exe'),
            shutil.which('dynsyslab-cli')]
    for c in cand:
        if c and os.path.exists(c):
            return c
    raise FileNotFoundError('dynsyslab-cli not found: set DYNSYSLAB_CLI or build native-suite-fast')


def _run(args, timeout=None):
    return subprocess.run([find_cli()] + args, capture_output=True, text=True, timeout=timeout, creationflags=BELOW_NORMAL)


def run_analytic(query, timeout=None):
    """Run one analytic query (dict); returns the parsed result, or {'error': text}."""
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, 'query.json')
        with open(path, 'w') as f:
            json.dump(query, f)
        r = _run(['analytic', path], timeout)
    try:
        return json.loads(r.stdout)
    except ValueError:
        return {'error': (r.stderr.strip() or r.stdout)[-500:]}


def system_block(name, params, driver=None, preset=None):
    s = {'name': name, 'parameters': params}
    if driver is not None:
        s['driver'] = driver
    if preset:
        s['preset'] = preset
    return s


def flip_cascade_request(name, params, freq, init, angles, amp_range, step, levels=12, settle=2000, spp=256, phase=0.0,
                         preset=None, tol=1e-13, orbit_tol=1e-11):
    """Request of the `flip_cascade` operation for a driven system (amplitude = bifurcation parameter)."""
    drv = {'amplitude': amp_range[0], 'frequency_hz': freq, 'phase_radians': phase}
    return {'schema': 'dynsyslab.analytic-query/v1', 'operation': 'flip_cascade',
            'system': system_block(name, params, drv, preset), 'initial_state': list(init), 'angle_components': list(angles),
            'steps_per_period': spp, 'amplitude_range': list(amp_range), 'initial_step': step, 'levels': levels,
            'settle_periods': settle, 'parameter_tolerance': tol, 'orbit_tolerance': orbit_tol}


def poincare_cascade_request(name, params, parameter, parameter_range, section, init, step, levels=6, merges=None,
                             drift=None, **extra):
    """Request of `poincare_cascade` for an autonomous flow: section = {'component','value','direction'} or normal form."""
    q = {'schema': 'dynsyslab.analytic-query/v1', 'operation': 'poincare_cascade', 'system': system_block(name, params),
         'parameter': parameter, 'parameter_range': list(parameter_range), 'section': section, 'initial_state': list(init),
         'step': step, 'levels': levels, 'initial_step': step}
    if merges:
        q['merges'] = merges
    if drift:
        q['return_time_drift'] = drift
    q.update(extra)
    return q


def map_cascade_request(family, start, step, levels=12, merges=8, **extra):
    """Request of `map_cascade` (double-double flips and merges of a map family); family is a name or a dict."""
    q = {'schema': 'dynsyslab.analytic-query/v1', 'operation': 'map_cascade',
         'family': family if isinstance(family, dict) else {'name': family},
         'parameter_start': start, 'parameter_step': step, 'levels': levels, 'merges': merges}
    q.update(extra)
    return q


def profile_requests(request, cascade, seeds=240, max_levels=10, seed_offset=1e-6, alpha=2.5029, tag='inf'):
    """One `renormalization_profile` request per flip of a flip_cascade result, evaluated at the flip's own orbit:
    {file name: query}. `request` is the flip_cascade request that produced `cascade` (it supplies system, steps)."""
    out = {}
    for m, f in enumerate(cascade['flips'][:max_levels]):
        q = {'schema': 'dynsyslab.analytic-query/v1', 'operation': 'renormalization_profile',
             'system': json.loads(json.dumps(request['system'])), 'orbit_guess': f.get('state') or f.get('cycle'),
             'period': f['period'], 'guess_amplitude': f['amplitude'], 'continuation_steps': 20,
             'angle_components': request.get('angle_components', []),
             'steps_per_period': request.get('steps_per_period', 256), 'seeds': seeds,
             'seed_offset': seed_offset * alpha ** (-m), 'max_bands': 160, 'grid_points': 201}
        out[f'profile_{tag}_m{m}.json'] = q
    return out


def solve_job(name, params, start, stop, output_step, driver=None, preset=None, rtol=1e-10, atol=1e-12, max_step=None,
              label='cascade'):
    """`dynsyslab.compute-job/v1` solve job of one trajectory sampled every output_step (RK45)."""
    job = {'schema': 'dynsyslab.compute-job/v1', 'kind': 'solve', 'label': label,
           'system': system_block(name, params, driver, preset),
           'time': {'start': 0, 'stop': stop, 'output_step': output_step},
           'initial_conditions': {'mode': 'explicit', 'count': 1, 'clusters': 1, 'values': [list(map(float, start))]},
           'controller': {'kind': 'none', 'settings': {}, 'target': {'kind': 'constant', 'state': [0] * len(start)}},
           'solver': {'method': 'RK45', 'rtol': rtol, 'atol': atol, 'max_internal_steps': 2000000000},
           'archive': {'enabled': True, 'data_role': 'free_training'}}
    if max_step:
        job['solver']['max_step'] = max_step
    return job


def run_solve(job, retries=3):
    """Run a solve job; returns (time, values) with values of shape (samples, state). The archive is removed."""
    for attempt in range(retries):
        d = tempfile.mkdtemp(prefix='cascade-')
        try:
            path = os.path.join(d, 'job.json')
            with open(path, 'w') as f:
                json.dump(job, f)
            r = _run(['run', path, '--archive-root', os.path.join(d, 'arch')])
            if r.returncode == 0:
                with np.load(json.loads(r.stdout)['archives'][0]) as z:
                    t, v = np.array(z['time']).ravel(), np.array(z['values'])
                return t, (v[0] if v.ndim == 3 else v)
            err = r.stdout[-600:] + r.stderr[-600:]
        finally:
            shutil.rmtree(d, ignore_errors=True)
    raise RuntimeError(err)


def flip_values(result):
    """Parameter values of the flips of any cascade result (flip_cascade 'amplitude', poincare_cascade 'parameter_value',
    map_cascade 'parameter') or of a plain list of numbers."""
    if isinstance(result, (list, tuple)):
        return [float(x) for x in result]
    out = []
    for f in result['flips']:
        for k in ('amplitude', 'parameter_value', 'parameter', 'c', 'a'):
            if k in f:
                out.append(float(f[k]))
                break
    return out
