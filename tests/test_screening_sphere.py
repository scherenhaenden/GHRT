"""Tests for models/screening/symmetron_sphere.py (pure stdlib)."""
from __future__ import annotations

import csv
import math
from pathlib import Path
import unittest

from models.screening import (
    CASSINI_GAMMA_BOUND,
    compute_linear_matched_charge,
    run_cassini_diagnostic,
    solve_cavity_threshold,
    solve_nonlinear_sphere,
)

REPO_ROOT = Path(__file__).resolve().parents[1]
ESFERAS_B_CSV = REPO_ROOT / "research" / "expansion-screening-2026-12-12" / "esferas_B.csv"


class TestCavityThreshold(unittest.TestCase):
    """Verify spherical cavity threshold (§4) and its asymptotic limits."""

    def test_marginal_limit_mw_to_zero(self) -> None:
        mu_in = 2.5
        res_exact_zero = solve_cavity_threshold(mu_in=mu_in, m_w=0.0)
        self.assertAlmostEqual(res_exact_zero.R_c, math.pi / (2.0 * mu_in), places=14)
        self.assertAlmostEqual(res_exact_zero.theta, 0.5 * math.pi, places=14)

        res_small = solve_cavity_threshold(mu_in=mu_in, m_w=1.0e-12)
        self.assertAlmostEqual(res_small.R_c, res_small.marginal_limit, places=10)
        self.assertLess(res_small.residual, 1.0e-12)

    def test_dirichlet_limit_mw_to_infinity(self) -> None:
        mu_in = 3.0
        res_inf = solve_cavity_threshold(mu_in=mu_in, m_w=math.inf)
        self.assertAlmostEqual(res_inf.R_c, math.pi / mu_in, places=14)
        self.assertAlmostEqual(res_inf.theta, math.pi, places=14)

        res_large = solve_cavity_threshold(mu_in=mu_in, m_w=1.0e12)
        self.assertAlmostEqual(res_large.R_c, res_large.dirichlet_limit, places=10)

    def test_intermediate_root_satisfies_matching_equation(self) -> None:
        for mu_in, m_w in [(1.0, 1.0), (2.0, 0.5), (0.7, 4.2)]:
            res = solve_cavity_threshold(mu_in=mu_in, m_w=m_w)
            self.assertGreater(res.theta, 0.5 * math.pi)
            self.assertLess(res.theta, math.pi)
            lhs = mu_in / math.tan(mu_in * res.R_c)
            self.assertAlmostEqual(lhs, -m_w, places=12)


class TestLinearMatchedCharge(unittest.TestCase):
    """Verify linear-matched spherical charge (§5) and validity flags."""

    def test_unscreened_small_body_limit(self) -> None:
        # x = m_in * R << 1, y = m_out * R << 1, rho_in >> mu^2 * M^2 => Q_eff -> 1
        res = compute_linear_matched_charge(
            M=1.0,
            mu=1.0,
            lam=1.0e-4,
            rho_in=1.0e4,
            rho_out=0.0,
            R=1.0e-5,
        )
        self.assertLess(res.x, 1.0e-2)
        self.assertLess(res.y, 1.0e-4)
        self.assertAlmostEqual(res.chi_R_over_chi_b, 1.0, places=4)
        self.assertAlmostEqual(res.Q_eff_lin, 1.0, places=3)
        self.assertTrue(res.interior_linear_valid)
        self.assertTrue(res.exterior_linear_valid)
        self.assertTrue(res.is_valid)

    def test_strongly_screened_regime_flags_linearization_failure(self) -> None:
        # x >> 1 + y => |chi_R - chi_b|/chi_b -> 1, exterior linearization fails
        res = compute_linear_matched_charge(
            M=1.0,
            mu=1.0,
            lam=1.0,
            rho_in=1.0e4,
            rho_out=0.0,
            R=0.5,
        )
        self.assertGreater(res.x, 10.0)
        self.assertGreater(res.exterior_excursion, 0.2)
        self.assertFalse(res.exterior_linear_valid)
        self.assertFalse(res.is_valid)


class TestNonlinearSphereBVP(unittest.TestCase):
    """Cross-validate the pure-stdlib nonlinear BVP solver against esferas_B.csv."""

    @staticmethod
    def _load_esferas_b_row(phi_str: str) -> dict[str, float]:
        with ESFERAS_B_CSV.open("r", newline="", encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                if row["Phi"] == phi_str:
                    return {k: float(v) for k, v in row.items()}
        raise AssertionError(f"Row with Phi={phi_str} not found in {ESFERAS_B_CSV}")

    def test_cross_validation_esferas_b(self) -> None:
        for phi_str in ("1e-10", "1e-06"):
            with self.subTest(Phi=phi_str):
                ref = self._load_esferas_b_row(phi_str)
                sol = solve_nonlinear_sphere(
                    M_over_Mpl=1.0e-4,
                    Phi=float(phi_str),
                )
                self.assertTrue(sol.converged)
                self.assertLess(sol.max_residual, 1.0e-10)

                for sol_attr, csv_col in (
                    ("u_R", "u_R"),
                    ("u_2R", "u_2R"),
                    ("Fchi_FN_2R", "Fchi_FN_2R"),
                ):
                    got = getattr(sol, sol_attr)
                    expected = ref[csv_col]
                    rel_err = abs(got - expected) / abs(expected)
                    self.assertLess(
                        rel_err,
                        1.0e-3,
                        msg=f"Phi={phi_str} {sol_attr}: got={got}, ref={expected}, rel_err={rel_err}",
                    )


class TestCassiniDiagnostic(unittest.TestCase):
    """Verify idealized Milky Way + Sun vs. Cassini PPN diagnostic."""

    def test_cassini_diagnostic_screening_suppression(self) -> None:
        res = run_cassini_diagnostic(M_over_Mpl=1.0e-4)
        self.assertLess(res.u_gal_used, 1.0e-2)
        self.assertLess(res.Q_eff_sun, 1.0e-2)
        # Verify linear-in-Q_mono PPN formula: |gamma - 1| = 4 * beta_b * beta_eff / (1 + 2 * beta_b * beta_eff)
        beta_b = 1.0 * res.u_gal_used
        expected_gamma = (4.0 * beta_b * res.beta_eff_sun) / (1.0 + 2.0 * beta_b * res.beta_eff_sun)
        self.assertAlmostEqual(res.gamma_ppn_minus_1_abs, expected_gamma, places=15)
        self.assertGreater(res.gamma_ppn_minus_1_abs, 1.0e-10)
        self.assertLess(res.gamma_ppn_minus_1_abs, CASSINI_GAMMA_BOUND)
        self.assertTrue(res.passes_bound)
        self.assertIn("Idealized", res.assumptions)
        self.assertIn("BENCHMARK", res.assumptions)

    def test_q_mono_separates_local_field_suppression(self) -> None:
        sol = solve_nonlinear_sphere(M_over_Mpl=1.0e-4, Phi=1.0e-6)
        self.assertGreater(sol.Q_mono, sol.Q_eff_nonlin)
        self.assertAlmostEqual(sol.Q_mono * (sol.u_2R / sol.u_b), sol.Q_eff_nonlin, places=14)


if __name__ == "__main__":
    unittest.main()
