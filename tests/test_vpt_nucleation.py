import math
import subprocess
import sys
import unittest
from pathlib import Path

from models.vpt_bounce_scan import bounce
from models.vpt_nucleation import calibrate, de_sitter_integral
from models.vpt_phase_diagram_sweep import classify, critical_density


ROOT = Path(__file__).resolve().parents[1]


class PhaseDiagramTests(unittest.TestCase):
    def test_barrier_near_spinodal(self):
        self.assertTrue(math.isclose(classify(1e-18)["barrier"], 1e-9, rel_tol=1e-14))

    def test_energy_sign_near_degeneracy(self):
        degeneracy = 3.0 / 16.0
        self.assertLess(classify(math.nextafter(degeneracy, 0.0))["delta_W"], 0.0)
        self.assertEqual(classify(degeneracy)["delta_W"], 0.0)
        self.assertGreater(classify(math.nextafter(degeneracy, 1.0))["delta_W"], 0.0)
        self.assertAlmostEqual(critical_density(degeneracy, 0.18, 1.0), 0.0075)
        self.assertEqual(classify(0.25)["phase"], "outer_extrema_merge")


class BounceTests(unittest.TestCase):
    def test_recovered_low_a_bounce(self):
        for h in (0.05, 0.025, 0.0125):
            with self.subTest(h=h):
                action, radius = bounce(0.02, h, rmax=600.0)
                self.assertAlmostEqual(action, 61.3386154, places=5)
                self.assertAlmostEqual(radius, 4.48571, places=4)

    def test_action_and_radius_near_degeneracy(self):
        action, radius = bounce(0.185, rmax=600.0)
        self.assertTrue(math.isclose(action, 7331034.60, rel_tol=1e-6))
        self.assertAlmostEqual(radius, 262.4703, places=3)

    def test_cli_signals_incomplete_scan(self):
        proc = subprocess.run(
            [sys.executable, "-B", "models/vpt_bounce_scan.py", "--rmax", "15",
             "--values", "0.18"],
            cwd=ROOT, capture_output=True, text=True, check=False,
        )
        self.assertEqual(proc.returncode, 1)
        self.assertIn("unresolved", proc.stdout)


class NucleationTests(unittest.TestCase):
    def test_reference_calibration(self):
        _, coefficient, _, (thin, fixed, recalibrated) = calibrate()
        self.assertAlmostEqual(coefficient, 294129.16, places=1)
        self.assertEqual(fixed.f_ev, thin.f_ev)
        self.assertAlmostEqual(fixed.action, 332.564768, places=5)
        self.assertAlmostEqual(math.exp(fixed.log_epsilon) / 4.65747e-24, 1.0, places=5)
        self.assertAlmostEqual(recalibrated.f_ev * 1e3, 0.39553096, places=7)
        self.assertAlmostEqual(math.exp(recalibrated.log_epsilon), 1e-3)

    def test_prefactor_and_target_are_independent_inputs(self):
        _, _, _, (thin, _, recalibrated) = calibrate(target_epsilon=1e-2, prefactor_ratio=2.0)
        self.assertAlmostEqual(thin.action - 285.748954, math.log(0.2), places=5)
        self.assertAlmostEqual(math.exp(recalibrated.log_epsilon), 1e-2)

    def test_finite_time_integral_and_small_loss(self):
        self.assertEqual(de_sitter_integral(0.0), 0.0)
        x = 1e-8
        self.assertTrue(math.isclose(de_sitter_integral(x), x**4 / 4, rel_tol=2e-8))
        kernel = de_sitter_integral(5705.038822873045)
        self.assertAlmostEqual(kernel, 5705.038822873045 - 11.0 / 6.0)
        exponent = 4.0 * math.pi / 3.0 * 4.65747e-24 * kernel
        self.assertEqual(math.exp(-exponent), 1.0)
        self.assertTrue(math.isclose(-math.expm1(-exponent), 1.112648e-19, rel_tol=1e-6))


if __name__ == "__main__":
    unittest.main()
