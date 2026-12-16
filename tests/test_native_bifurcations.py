"""The Python chain from period doublings to the marks on a bifurcation diagram."""
import os
from pathlib import Path
import tempfile
import unittest
import json
import math
import subprocess
from dynsyslab_client.bifurcations import band_merges, flip_cascade, stroboscopic_map, sweep_clock

ROOT = Path(__file__).resolve().parents[1]
CLI = Path(os.environ.get('DYNSYSLAB_CLI', ROOT / 'build/native-suite-fast/bin/dynsyslab-cli.exe'))


@unittest.skipUnless(CLI.is_file(), 'native CLI unavailable')
class Bifurcations(unittest.TestCase):
    """Reports pass from query to query without a number copied by hand."""
    def test_cascade_to_merges_to_clock(self):
        system = dict(name='nonlinear_pendulum',
                      parameters=dict(length_m=1, mass_kg=1, gravity_m_s2=2.25, damping_n_m_s=0.75),
                      driver=dict(amplitude=2.385, frequency_hz=0.15915494309189535, phase_radians=0))
        cascade = flip_cascade(dict(system=system, initial_state=[-1.5707963267948966, 0], angle_components=[0],
                                    steps_per_period=256, amplitude_range=[2.385, 2.43675], initial_step=0.001,
                                    levels=5, settle_periods=2000), executable=CLI)
        self.assertEqual(len(cascade['flips']), 5)
        merges = band_merges(dict(system=system, map=dict(kind='forced'), angle_components=[0], cascade=cascade,
                                  levels=1, predict=4), executable=CLI)
        self.assertAlmostEqual(merges['clock']['accumulation'] / 2.25, 1.08284027060, places=7)
        self.assertEqual(merges['clock']['merges'][0], merges['merges'][0]['parameter'])
        with tempfile.TemporaryDirectory() as root:
            sweep_clock(merges, root, scale=2.25, executable=CLI)
            self.assertTrue(any(Path(root).rglob('*.json')))

    def test_stroboscopic_map_batch(self):
        system = dict(name='nonlinear_pendulum',
                      parameters=dict(length_m=1, mass_kg=1, gravity_m_s2=2.25, damping_n_m_s=0.75),
                      driver=dict(amplitude=2.4363906088502557, frequency_hz=0.15915494309189535, phase_radians=0))
        out = stroboscopic_map(dict(system=system, points=[[0.3, 1.2], [2.9, -0.4]], periods=4, monodromy=True,
                                    angle_components=[0], steps_per_period=256, threads=2), executable=CLI)
        self.assertEqual(len(out['images']), 2)
        for m in out['monodromies']:
            ad, bc = m[0] * m[3], m[1] * m[2]   # det is tiny next to the entries: compare on the cancellation scale
            self.assertLess(abs(ad - bc - math.exp(-2 * math.pi * 0.75 * 4)), 1e-12 * (abs(ad) + abs(bc)))

    def test_josephson_bias_as_bifurcation_parameter(self):
        """theta'' + 0.5 theta' + sin theta = b + gamma cos(2t/3): a gamma flip at b = 0.3 is found again in b."""
        system = dict(name='nonlinear_pendulum',
                      parameters=dict(length_m=1, mass_kg=1, gravity_m_s2=1, damping_n_m_s=0.5, bias_torque_n_m=0.3),
                      driver=dict(amplitude=1.70, frequency_hz=1 / (3 * math.pi), phase_radians=0))
        common = dict(angle_components=[0], steps_per_period=256, levels=1)
        in_gamma = flip_cascade(dict(system=system, initial_state=[0, 0], amplitude_range=[1.70, 1.80],
                                     initial_step=0.002, settle_periods=1000, **common), executable=CLI)
        flip = in_gamma['flips'][0]
        self.assertEqual(in_gamma['parameter'], 'driver_amplitude')
        self.assertEqual(flip['amplitude'], flip['parameter_value'])
        at_flip = dict(system, driver=dict(system['driver'], amplitude=flip['amplitude']))
        in_bias = flip_cascade(dict(system=at_flip, initial_state=flip['state'], parameter='bias_torque_n_m',
                                    parameter_range=[0.31, 0.29], initial_step=0.0005, settle_periods=200, **common),
                               executable=CLI)
        self.assertEqual(in_bias['parameter'], 'bias_torque_n_m')
        self.assertNotIn('amplitude', in_bias['flips'][0])
        self.assertAlmostEqual(in_bias['flips'][0]['parameter_value'], 0.3, places=8)
        with self.assertRaises(Exception):   # a parameter the field does not use
            flip_cascade(dict(system=at_flip, initial_state=[0, 0], parameter='no_such_parameter',
                              parameter_range=[0, 1], initial_step=0.01, **common), executable=CLI)
        def half_period(s):   # exit code of the half_period_map query
            with tempfile.TemporaryDirectory() as root:
                path = Path(root) / 'q.json'
                path.write_text(json.dumps(dict(schema='dynsyslab.analytic-query/v1', operation='half_period_map', system=s,
                                                angle_components=[0], reflection=[-1, -1], points=[[0.1, 0.2]])))
                return subprocess.run([str(CLI), 'analytic', str(path)], capture_output=True, timeout=60).returncode
        self.assertNotEqual(half_period(system), 0)   # the bias breaks the half-period symmetry
        self.assertEqual(half_period(dict(system, parameters={**system['parameters'], 'bias_torque_n_m': 0})), 0)


if __name__ == '__main__':
    unittest.main()
