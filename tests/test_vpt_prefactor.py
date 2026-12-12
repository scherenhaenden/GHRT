import math
import subprocess
import sys
import unittest
from pathlib import Path

from models.vpt_prefactor import (
    _counterterms,
    extract_bounce_profile,
    bessel_i_ratio,
    compute_one_loop_prefactor,
)

ROOT = Path(__file__).resolve().parents[1]


class TestVptPrefactor(unittest.TestCase):
    def test_bessel_i_ratio_bounds_and_small_z_limit(self) -> None:
        self.assertEqual(bessel_i_ratio(1, 0.0), 0.0)
        self.assertAlmostEqual(bessel_i_ratio(0, 1e-8) / (1e-8 / 2.0), 1.0, places=10)
        self.assertAlmostEqual(bessel_i_ratio(2, 1e-8) / (1e-8 / 6.0), 1.0, places=10)
        for nu in (0, 1, 5, 20):
            r = bessel_i_ratio(nu, 3.5)
            self.assertGreater(r, 0.0)
            self.assertLess(r, 1.0)

    def test_negative_mode_and_translational_zero_mode(self) -> None:
        res = compute_one_loop_prefactor(0.02, l_max=20, h=0.05, rmax=500.0)
        self.assertEqual(res.r0_nodes, 1)
        self.assertLess(res.r0_negative_mode, 0.0)
        self.assertLess(abs(res.r1_zero_mode_residual), 1.0e-7)
        self.assertGreater(res.r1_prime_zero_removed, 0.0)
        self.assertGreater(res.prefactor_over_e_star4, 0.0)

    def test_uv_subtraction_converges_with_l_max(self) -> None:
        res_20 = compute_one_loop_prefactor(0.02, l_max=20, h=0.05, rmax=500.0)
        res_30 = compute_one_loop_prefactor(0.02, l_max=30, h=0.05, rmax=500.0)
        rel_diff = abs(res_30.f_recalibrated_ev - res_20.f_recalibrated_ev) / res_30.f_recalibrated_ev
        self.assertLess(rel_diff, 5.0e-3)
        self.assertLess(abs(res_30.d_ren_dimless / res_20.d_ren_dimless - 1), 0.006)

    def test_finite_term_and_radial_refinement(self):
        profile = extract_bounce_profile(0.05, h=0.05)
        first, second, finite = _counterterms(profile, math.sqrt(0.05))
        changed = _counterterms(profile, 2 * math.sqrt(0.05))
        self.assertEqual(changed[:2], (first, second))
        self.assertAlmostEqual(changed[2] - finite, -second * math.log(2), places=11)
        fine = compute_one_loop_prefactor(0.05, h=0.025, l_max=24)
        self.assertAlmostEqual(fine.prefactor_over_e_star4, 0.1128783, places=5)
        self.assertLess(abs(fine.r1_zero_mode_residual), 1e-8)

    def test_cli_runs_cleanly(self) -> None:
        proc = subprocess.run(
            [sys.executable, "-B", "models/vpt_prefactor.py", "--values", "0.02"],
            cwd=ROOT,
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stderr)
        self.assertIn("1-loop O(4) Gelfand-Yaglom prefactor", proc.stdout)
        self.assertIn("0.0200", proc.stdout)


if __name__ == "__main__":
    unittest.main()
