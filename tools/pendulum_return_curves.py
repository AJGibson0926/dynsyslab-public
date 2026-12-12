
"""Fit and validate local scalar pendulum returns from archived full-system strobe states.

Requires NumPy and SciPy. The sweep must retain successive (theta, velocity) states.
Outputs a Viewer overlay and a per-parameter validation record. No archive data is modified.
"""
import argparse
from collections import defaultdict
import io
import json
from pathlib import Path
import sqlite3

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq
from scipy.signal import find_peaks


def wrap(angle):
    return (angle + np.pi) % (2 * np.pi) - np.pi


def states(root, sweep, low, high, stride, mix):
    with (sqlite3.connect((root / 'job_manager/state.sqlite').as_uri() + '?mode=ro', uri=True) as index,
          sqlite3.connect((root / 'bifurcations/nonlinear_pendulum.sqlite').as_uri()
                          + '?mode=ro', uri=True) as pack):
        groups = defaultdict(list)
        settings = set()
        for coordinate, path, row, key in index.execute(
            'select coordinate,chunk_path,orbit_row,settings_key from sweep_points '
            'where sweep_id=? and coordinate between ? and ? order by coordinate,orbit_row',
            (sweep, low, high),
        ):
            groups[coordinate].append((path, row))
            settings.add(key)
        if len(settings) != 1:
            raise ValueError('Expected one settings group with retained sweep samples')
        key = settings.pop()
        description = json.loads(index.execute(
            'select description_json from sweep_settings where settings_key=?', (key,)
        ).fetchone()[0])
        system = description['system']
        axes = description['axes']
        if (system['name'] != 'nonlinear_pendulum' or len(axes) != 1
                or axes[0][0] != 'system.driver.amplitude'
                or description['section'].get('sampling') != 'stroboscopic'
                or description['time'].get('coordinate_system') != 'dimensional'):
            raise ValueError('Expected a dimensional driven-pendulum amplitude sweep sampled at the drive phase')
        pendulum = system['parameters']
        driver = system['driver']
        inertia = pendulum['mass_kg'] * pendulum['length_m'] ** 2
        physics = (pendulum['damping_n_m_s'] / inertia, pendulum['gravity_m_s2'] / pendulum['length_m'],
                   axes[0][1] / inertia, driver['frequency_hz'], driver.get('phase_rad', 0.0))
        previous = None
        for coordinate in list(groups)[::stride]:
            # Keep a single initial-condition branch instead of pooling coexisting attractors.
            path, row = groups[coordinate][0]
            if path != previous:
                archive = root / path
                blob = archive.read_bytes() if archive.exists() else pack.execute(
                    'select npz from chunks where path=?', (path,)
                ).fetchone()[0]
                with np.load(io.BytesIO(blob), allow_pickle=False) as data:
                    retained = data[next(name for name in ('section_state', 'sample_state', 'state', 'states')
                                         if name in data)]
                    offsets = np.r_[0, np.cumsum(data['sample_count'].astype(int))]
                previous = path
            theta, velocity = retained[offsets[row]:offsets[row + 1], :2].T
            if len(theta) < 400:
                yield coordinate, key, None, None, None, physics
                continue
            n = len(theta) * 2 // 3
            angles = np.sort(wrap(theta[:n]))
            gaps = np.diff(np.r_[angles, angles[0] + 2 * np.pi])
            cut = int(np.argmax(gaps))
            center = angles[(cut + 1) % len(angles)] + (2 * np.pi - gaps[cut]) / 2
            theta = center + wrap(theta - center)
            yield coordinate, key, theta + mix * velocity, theta, velocity, physics


def check_full_itinerary(forward, lift, speed, critical, scalar, theta, parameter, physics, mix, lower, width,
                         exponent, order):
    damping, gravity, amplitude_scale, frequency, phase = physics
    period = 1 / frequency
    angular_frequency = 2 * np.pi * frequency
    def acceleration(t, angle, angular_speed):
        return (amplitude_scale * parameter * np.cos(angular_frequency * t + phase)
                - gravity * np.sin(angle) - damping * angular_speed)

    # At the strobe the drive phase repeats. Compare maps on the same continuous angle chart.
    def integrate(initial, periods, tolerance):
        initial = np.asarray(initial).reshape(-1, 2)
        times = period * np.arange(1, periods + 1)
        def rhs(t, state):
            angle, angular_speed = state.reshape(-1, 2).T
            return np.column_stack((angular_speed, acceleration(t, angle, angular_speed))).ravel()
        result = solve_ivp(rhs, (0, times[-1]), initial.ravel(), method='DOP853',
                           rtol=tolerance, atol=tolerance / 100, t_eval=times, max_step=period / 8)
        if not result.success:
            raise ValueError(result.message)
        return result.y.T.reshape(periods, -1, 2)

    lift_derivative, speed_derivative = lift.derivative(), speed.derivative()

    def projected_slope(at):
        # Propagate the tangent to the reconstructed state through one full
        # strobe. Its projection gives the derivative of the scalar return.
        def rhs(t, state):
            angle, angular_speed, dangle, dspeed = state
            return (angular_speed, acceleration(t, angle, angular_speed), dspeed,
                    -gravity*np.cos(angle)*dangle - damping*dspeed)

        initial = [lift(at), speed(at), lift_derivative(at), speed_derivative(at)]
        result = solve_ivp(rhs, (0, period), initial, method='DOP853',
                           rtol=2e-12, atol=2e-14, max_step=period / 8)
        if not result.success:
            raise ValueError(result.message)
        return float((result.y[2, -1] + mix * result.y[3, -1]) / width)

    # Use the observed support to bracket the smooth critical point. An
    # unresolved turning point must not spawn an apparently precise Q-curve.
    left, right = max(forward.x[0], critical - .035), min(forward.x[-1], critical + .035)
    sense = -1 if forward(critical) > .5 * (forward(left) + forward(right)) else 1
    slope_left, slope_right = projected_slope(left), projected_slope(right)
    bracket = left, right
    if not (sense * slope_left < 0 < sense * slope_right):
        # A second turning point can lie inside the fitted neighborhood
        # even though both outer slopes have the same sign.
        positions = np.linspace(left, right, 9)
        slopes = [slope_left, *(projected_slope(at) for at in positions[1:-1]), slope_right]
        candidates = [(a, b) for a, b, da, db in zip(positions, positions[1:], slopes, slopes[1:])
                      if sense * da < 0 < sense * db]
        if not candidates:
            return None, 'full-system turning point is not bracketed'
        bracket = min(candidates, key=lambda ab: abs(sum(ab) / 2 - critical))
    critical = float(brentq(projected_slope, *bracket, xtol=2e-10))
    if min(critical - left, right - critical) < .003:
        return None, 'full-system turning point left the fitted neighborhood'
    critical_slope = projected_slope(critical)
    if abs(critical_slope) > 1e-6:
        # A numerical root at a derivative jump in the interpolated lift
        # is not a stationary point of the reconstructed return.
        return None, 'full-system projected slope did not vanish'
    validation_starts = scalar[:len(scalar) - order]
    neighbors = np.argsort(abs(validation_starts - critical))[:7]
    if len(neighbors) < 7 or np.max(abs(validation_starts[neighbors] - critical)) > .05:
        return None, 'independent trajectory misses the refined critical point'
    uncertainty = min(.004, max(.0005, float(np.median(abs(validation_starts[neighbors] - critical)))))
    seeds = [[lift(at), speed(at)] for at in (critical, critical - uncertainty, critical + uncertainty)]
    tolerance = max(2e-13, 2e-10 * np.exp(-exponent * order))
    refined = integrate(seeds, order, tolerance)
    repeated = integrate(seeds[0], order, max(2e-14, tolerance / 16))
    q, errors, sensitivities = [], [], []
    for j, (row, confirm) in enumerate(zip(refined, repeated)):
        value = float(wrap(confirm[0, 0]))
        numerical = abs(float(wrap(row[0, 0] - value)))
        sensitivity = float(np.max(abs(wrap(row[1:, 0] - value))))
        error = float(np.sqrt(np.mean(wrap(theta[neighbors + j + 1] - value) ** 2)))
        if error > .075 or sensitivity > .065 or numerical > 2e-4:
            break
        q.append(value)
        errors.append(error)
        sensitivities.append(sensitivity)
    if len(q) < 2:
        return None, 'refined critical orbit did not validate'
    return {'q': q, 'critical_orbit_rmse_rad': errors, 'seed_sensitivity_rad': sensitivities,
            'integration_rtol': float(tolerance), 'critical_coordinate': critical,
            'critical_projected_slope': critical_slope}, None


def fit_return(coordinate, theta, velocity, parameter, physics, mix, order):
    if theta is None or np.ptp(theta) < .06:
        return None, 'short or collapsed orbit'
    end = len(theta) * 2 // 3
    lower = np.min(coordinate[:end])
    width = np.ptp(coordinate[:end])
    if width <= 1e-8:
        return None, 'collapsed scalar support'
    scalar = (coordinate - lower) / width
    x, y, angle = scalar[:end - 1], scalar[1:end], theta[:end - 1]
    state_speed = velocity[:end - 1]
    if len(np.unique(np.round(x, 5))) < 60:
        return None, 'insufficient distinct returns'
    grid = np.linspace(0, 1, 97)
    locations, predictions, lifts, speeds = [], [], [], []
    for center in grid:
        offset = x - center
        closest = np.argpartition(np.abs(offset), 15)[:16]
        if np.max(np.abs(offset[closest])) > .075:
            continue
        # Local linear fit avoids slope bias near a support edge.
        design = np.column_stack((np.ones(len(closest)), offset[closest]))
        estimate, *_ = np.linalg.lstsq(
            design, np.column_stack((y[closest], angle[closest], state_speed[closest])), rcond=None
        )
        locations.append(center)
        predictions.append(estimate[0, 0])
        lifts.append(estimate[0, 1])
        speeds.append(estimate[0, 2])
    if len(locations) < 32:
        return None, 'insufficient supported map knots'
    forward = PchipInterpolator(locations, predictions, extrapolate=False)
    lift = PchipInterpolator(locations, lifts, extrapolate=False)
    speed = PchipInterpolator(locations, speeds, extrapolate=False)
    valid_x, valid_y = scalar[end:-1], scalar[end + 1:]
    validation = forward(valid_x) - valid_y
    finite = np.isfinite(validation)
    if finite.mean() < .95:
        return None, 'held-out returns outside fitted support'
    error = np.sqrt(np.mean(validation[finite] ** 2))
    derivative = np.abs(forward.derivative()(valid_x[finite]))
    exponent = np.mean(np.log(np.maximum(derivative, 1e-8)))
    angle_error = np.sqrt(np.nanmean((lift(valid_x) - theta[end:-1]) ** 2))
    if error > .025 or angle_error > .025 or exponent < .025:
        return None, 'held-out return, angle or expansion test failed'
    knots, values = np.asarray(locations), np.asarray(predictions)
    peaks = np.r_[find_peaks(values, prominence=.075)[0], find_peaks(-values, prominence=.075)[0]]
    if len(peaks) != 1:
        return None, 'requires one well-resolved turning point'
    critical = knots[peaks[0]]
    if not .10 < critical < .90:
        return None, 'turning point too close to a support edge'
    try:
        checked, failure = check_full_itinerary(forward, lift, speed, critical, scalar[end:], theta[end:],
            parameter, physics, mix, lower, width, exponent, order)
    except ValueError as error:
        return None, str(error)
    if checked is None:
        return None, failure
    return {
        **checked,
        'normalized_return_rmse': float(error),
        'angle_lift_rmse_rad': float(angle_error),
        'held_out_scalar_log_expansion': float(exponent),
        'held_out_returns': int(finite.sum()),
    }, None


def curve_segments(records, order):
    series = []
    for i in range(order):
        x, y = [], []
        for record in records + [{}]:
            values = record.get('q', [])
            if i < len(values) and y and abs(float(wrap(values[i] - y[-1]))) > .13:
                if len(x) >= 2:
                    series.append({'label': f'Q{i + 1}', 'x': x, 'y': y})
                x, y = [], []
            if i < len(values):
                x.append(record['parameter'])
                y.append(values[i])
            else:
                if len(x) >= 2:
                    series.append({'label': f'Q{i + 1}', 'x': x, 'y': y})
                x, y = [], []
    return series


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path)
    parser.add_argument('sweep')
    parser.add_argument('low', type=float)
    parser.add_argument('high', type=float)
    parser.add_argument('output', type=Path)
    parser.add_argument('--mix', type=float, default=-.8, help='coefficient of velocity in the projection')
    parser.add_argument('--stride', type=int, default=1)
    parser.add_argument('--order', type=int, default=8)
    args = parser.parse_args()
    records = []
    key = ''
    for parameter, key, scalar, theta, velocity, physics in states(
            args.archive.resolve(), args.sweep, args.low, args.high, args.stride, args.mix):
        result, failure = fit_return(scalar, theta, velocity, parameter, physics, args.mix, args.order)
        records.append({'parameter': parameter, **(result if result else {'rejected': failure})})
    if not records:
        raise ValueError('No archived parameter points are in the requested range')
    series = curve_segments(records, args.order)
    accepted = sum('q' in record for record in records)
    print(f'{accepted} / {len(records)} parameters passed. {len(series)} contiguous curve segments.')
    args.output.write_text(json.dumps({
        'schema': 'dynsyslab.sweep-curves/v1',
        'kind': 'q_curves',
        'settings_key': key,
        'method': 'Held-out scalar return map with variational turning-point refinement and full-equation critical itineraries',
        'source_sweep': args.sweep,
        'velocity_mix': args.mix,
        'curves': series,
        'validation': records,
    }, indent=2, allow_nan=False) + '\n', encoding='utf-8')


if __name__ == '__main__':
    main()
