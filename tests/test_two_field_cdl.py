import math
import subprocess
import sys
import unittest
from pathlib import Path

from models.cdl_bounce import cdl_bounce
from models.two_field_cdl import (
    TwoFieldParams,
    evolve_open_flrw,
    solve_two_field_cdl,
)

ROOT = Path(__file__).resolve().parents[1]


class TestTwoFieldCDLBounce(unittest.TestCase):
    def test_thin_wall_default_preserves_shooting_offset(self):
        # The central offset is smaller than the spacing of floats near the minimum.
        p = TwoFieldParams(eps_g=0.005)
        res = solve_two_field_cdl(p, r_max=120.0)
        self.assertAlmostEqual(res.action, 65075.96, delta=0.3)
        self.assertAlmostEqual(res.radius_x50, 53.1692, delta=0.001)
        self.assertLess(res.max_constraint_residual, 2e-5)
        self.assertLess(res.tail_indicator, 1e-8)
        with self.assertRaisesRegex(RuntimeError, "outside the domain"):
            solve_two_field_cdl(p, r_max=30)

    def test_decoupled_kappa_zero_matches_1d_cdl(self) -> None:
        p = TwoFieldParams(a_high=0.05, kappa=0.0, u_f=0.0, eps_g=0.01)
        res_1d = cdl_bounce(0.05, eps_g=0.01, h=0.025)
        res_2d = solve_two_field_cdl(p, h=0.025, r_max=35.0)
        self.assertTrue(res_2d.converged)
        self.assertEqual(res_2d.u_excursion, 0.0)
        self.assertLess(res_2d.max_field_residual, 1.0e-9)
        self.assertLess(res_2d.max_constraint_residual, 1.0e-6)
        rel_err = abs(res_2d.action - res_1d.action) / res_1d.action
        self.assertLess(rel_err, 5.0e-4)

    def test_coupled_kappa_activates_chi_and_lowers_action(self) -> None:
        p0 = TwoFieldParams(a_high=0.05, kappa=0.0, u_f=0.5, eps_g=0.005)
        p1 = TwoFieldParams(a_high=0.055, kappa=0.02, u_f=0.5, eps_g=0.005)
        res0 = solve_two_field_cdl(p0, h=0.05, r_max=45.0)
        res1 = solve_two_field_cdl(p1, h=0.05, r_max=45.0)
        self.assertTrue(res1.converged)
        self.assertGreater(res1.u0, p1.u_f)
        self.assertGreater(res1.u_excursion, 1.0e-2)
        self.assertLess(res1.action, res0.action)
        self.assertLess(res1.max_field_residual, 1.0e-9)
        self.assertLess(res1.max_constraint_residual, 1.0e-5)


class TestOpenFLRWContinuation(unittest.TestCase):
    def test_constant_positive_vacuum_matches_exact_sinh(self) -> None:
        p = TwoFieldParams(a_high=0.18, kappa=0.0, u_f=0.0, w0=0.25, eps_g=0.1)
        h0 = math.sqrt(p.eps_g * p.w0)
        flrw = evolve_open_flrw(0.0, 0.0, p, t_start=1.0e-3, t_max=15.0, dt=5.0e-3, n_output=50)
        self.assertEqual(flrw.outcome, "ACCELERATING_AT_END")
        self.assertAlmostEqual(flrw.e_folds_accelerated, math.log(flrw.a_final / flrw.samples[0].a), places=9)
        self.assertAlmostEqual(flrw.e_folds_after_curvature, math.log(h0 * flrw.a_final), places=6)
        early = evolve_open_flrw(0.0, 0.0, p, t_max=0.1)
        self.assertGreater(early.e_folds_accelerated, 1)
        self.assertEqual(early.e_folds_after_curvature, 0)
        self.assertLess(flrw.max_constraint_residual, 1.0e-10)
        last = flrw.samples[-1]
        a_exact = math.sinh(h0 * last.t) / h0
        self.assertLess(abs(last.a - a_exact) / a_exact, 1.0e-8)

    def test_negative_potential_reaches_turnaround(self) -> None:
        # False vacuum at w0=0, interior near true vacuum where W < 0 => turnaround only
        p = TwoFieldParams(a_high=0.05, kappa=0.0, u_f=0.0, eps_g=0.05)
        flrw = evolve_open_flrw(0.95, 0.0, p, t_start=1.0e-3, t_max=30.0, dt=5.0e-3, n_output=60)
        self.assertEqual(flrw.outcome, "TURNAROUND")
        self.assertLess(flrw.max_constraint_residual, 1.0e-8)

    def test_end_to_end_cdl_to_open_flrw(self) -> None:
        p = TwoFieldParams(a_high=0.055, kappa=0.02, u_f=0.5, eps_g=0.005)
        cdl = solve_two_field_cdl(p, h=0.05, r_max=45.0)
        flrw = evolve_open_flrw(cdl.x0, cdl.u0, p, t_max=20.0)
        self.assertLess(flrw.max_constraint_residual, 1.0e-9)
        self.assertGreater(flrw.a_final, 1.0)

    def test_cli_runs_cleanly(self) -> None:
        proc = subprocess.run(
            [
                sys.executable,
                "-B",
                "models/two_field_cdl.py",
                "--a-high",
                "0.055",
                "--kappa",
                "0.02",
                "--u-f",
                "0.5",
                "--eps-g",
                "0.005",
                "--r-max",
                "45",
            ],
            cwd=ROOT,
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stderr)
        self.assertIn("CDL 2-field:", proc.stdout)
        self.assertIn("Open-FLRW continuation:", proc.stdout)


if __name__ == "__main__":
    unittest.main()
