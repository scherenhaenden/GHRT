import csv
import math
import subprocess
import sys
import unittest
from pathlib import Path

from models.background.symmetron_background import (
    BackgroundParams,
    solve_background,
    solve_lcdm,
)
from models.perturbations.linear_growth import (
    compton_scale_mpc_inv,
    geff_over_gn,
    local_mass_squared,
    solve_growth,
    smoothed_growth,
)


ROOT = Path(__file__).resolve().parents[1]
CONJUNTO_CSV = ROOT / "research" / "expansion-screening-2026-12-12" / "conjunto.csv"


def _load_conjunto_rows() -> dict[float, dict[str, float]]:
    rows: dict[float, dict[str, float]] = {}
    with CONJUNTO_CSV.open("r", newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            rows[float(row["M_Mpl"])] = {k: float(v) for k, v in row.items()}
    return rows


class WindowTests(unittest.TestCase):
    def test_window_derivative_matches_finite_change(self):
        def modes(time):
            return [(k, 2 * k, math.exp(rate * time), rate)
                    for k, rate in ((0.0001, 1), (0.02, 0.8), (0.1, 1.5), (1.0, 2))]
        step = 1e-5
        sigma, derivative = smoothed_growth(modes(0), 8 / 0.674)
        right, left = [smoothed_growth(modes(t), 8 / 0.674)[0] for t in (step, -step)]
        self.assertAlmostEqual(derivative, (right - left) / (2 * step), places=8)
        self.assertGreater(derivative / sigma, 0.8)
        self.assertLess(derivative / sigma, 2)
        with self.assertRaises(ValueError):
            smoothed_growth(modes(0)[::-1], 8)


class SymmetronBackgroundTests(unittest.TestCase):
    def test_exact_lcdm_recovery_when_beta_zero(self):
        params = BackgroundParams(m_over_mpl=1e-3, beta_v=0.0, omega_m=0.315, omega_l=0.685)
        res = solve_background(params, rtol=1e-9)
        max_rel = 0.0
        for s in res.samples:
            h_lcdm = solve_lcdm(s.z_j, params.omega_m, params.omega_l, params.omega_r, params.h_ref)
            rel = abs(s.h_j / h_lcdm - 1.0)
            max_rel = max(max_rel, rel)
            self.assertEqual(s.a_conf, 1.0)
            self.assertEqual(s.c_factor, 1.0)
        self.assertLess(max_rel, 1e-10)

    def test_radiation_lcdm_recovery_when_beta_zero(self):
        params = BackgroundParams(
            m_over_mpl=1e-3, beta_v=0.0, omega_m=0.315, omega_l=0.685, omega_r=9.2e-5
        )
        res = solve_background(params, rtol=1e-9)
        for s in res.samples:
            h_lcdm = solve_lcdm(s.z_j, params.omega_m, params.omega_l, params.omega_r, params.h_ref)
            self.assertLess(abs(s.h_j / h_lcdm - 1.0), 1e-10)

    def test_matter_dominated_q0_half_when_l_zero(self):
        params = BackgroundParams(m_over_mpl=1e-3, beta_v=0.0, omega_m=0.315, omega_l=0.0)
        res = solve_background(params, rtol=1e-9)
        self.assertTrue(math.isclose(res.q_j0, 0.5, rel_tol=1e-10, abs_tol=1e-10))

    def test_cross_validation_against_conjunto_csv(self):
        conjunto = _load_conjunto_rows()
        for m_val in (1e-4, 3e-4):
            with self.subTest(m_over_mpl=m_val):
                ref = conjunto[m_val]
                res = solve_background(BackgroundParams(m_over_mpl=m_val))
                self.assertLess(abs(res.u_bg / ref["u_bg"] - 1.0), 1e-6)
                self.assertLess(abs(res.h_j0 / ref["HJ0"] - 1.0), 1e-6)
                self.assertLess(abs(res.q_j0 / ref["qJ0"] - 1.0), 1e-6)


class LinearGrowthTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.params = BackgroundParams(m_over_mpl=3e-4)
        cls.bg = solve_background(cls.params)

    def test_geff_over_gn_limits_and_compton_midpoint(self):
        s0 = self.bg.samples[-1]
        k_compton = compton_scale_mpc_inv(s0, self.params, mass_def="physical")

        g_ir = geff_over_gn(1e-6 * k_compton, s0, self.params, mass_def="physical")
        g_uv = geff_over_gn(1e6 * k_compton, s0, self.params, mass_def="physical")
        g_mid = geff_over_gn(k_compton, s0, self.params, mass_def="physical")

        expected_uv = 1.0 + 2.0 * (s0.beta_eff ** 2)
        expected_mid = 1.0 + s0.beta_eff ** 2
        self.assertTrue(math.isclose(g_ir, 1.0, rel_tol=1e-10))
        self.assertTrue(math.isclose(g_uv, expected_uv, rel_tol=1e-10))
        self.assertTrue(math.isclose(g_mid, expected_mid, rel_tol=1e-12))

    def test_mass_definition_difference_equals_alpha_squared_rho_e(self):
        for idx in (0, len(self.bg.samples) // 2, len(self.bg.samples) - 1):
            s = self.bg.samples[idx]
            m_phys2 = local_mass_squared(s, self.params, mass_def="physical")
            m_aux2 = local_mass_squared(s, self.params, mass_def="auxiliary")
            # In H_ref^2 units (M_Pl = H_ref = 1): alpha^2 * rho_E = (beta_eff)^2 * (3 * Omega_m * a_E^-3 * A)
            alpha2_rho_e = (s.beta_eff ** 2) * (3.0 * self.params.omega_m * (s.a_e ** -3) * s.a_conf)
            self.assertLessEqual(abs((m_aux2 - m_phys2) - alpha2_rho_e), 1e-13 * m_aux2)

        # Also check at larger M/M_Pl = 1e-2 where the relative difference is well above float64 rounding
        p_large = BackgroundParams(m_over_mpl=1e-2)
        bg_large = solve_background(p_large)
        s0 = bg_large.samples[-1]
        m_p2 = local_mass_squared(s0, p_large, mass_def="physical")
        m_a2 = local_mass_squared(s0, p_large, mass_def="auxiliary")
        a2_rho = (s0.beta_eff ** 2) * (3.0 * p_large.omega_m * (s0.a_e ** -3) * s0.a_conf)
        self.assertTrue(math.isclose(m_a2 - m_p2, a2_rho, rel_tol=1e-8))
        self.assertLessEqual(abs((m_a2 - m_p2) - a2_rho), 1e-14 * m_a2)

    def test_einstein_de_sitter_growth_limit(self):
        eds_params = BackgroundParams(m_over_mpl=1e-3, beta_v=0.0, omega_m=1.0, omega_l=0.0)
        eds_bg = solve_background(eds_params, rtol=1e-9)
        curve = solve_growth(eds_bg, k_mpc_inv=0.1, mass_def="physical", rtol=1e-9)
        for gs in curve.samples:
            self.assertTrue(math.isclose(gs.f_g, 1.0, rel_tol=1e-7, abs_tol=1e-7))

    def test_clis_run_cleanly(self):
        for cmd in (
            [sys.executable, "-B", "models/background/symmetron_background.py", "--m-over-mpl", "3e-4"],
            [sys.executable, "-B", "models/perturbations/linear_growth.py", "--m-over-mpl", "3e-4"],
        ):
            proc = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True, check=False)
            self.assertEqual(proc.returncode, 0, msg=proc.stderr)
            self.assertIn("[DERIVATION]", proc.stdout)
            self.assertIn("[BENCHMARK]", proc.stdout)

    def test_adaptive_ic_bracket_for_large_b_parameter(self) -> None:
        # b = (beta_v * M_over_Mpl)^2 = 1.0 shifts adiabatic root outside [-1e-2, 1e-2]
        bg = solve_background(
            BackgroundParams(m_over_mpl=1.0e-2, beta_v=100.0),
            rtol=1e-5,
            n_output=51,
        )
        self.assertGreater(bg.u_bg, 0.9)
        self.assertLess(bg.u_bg, 1.0)
        self.assertGreater(bg.min_c, 0.9)


if __name__ == "__main__":
    unittest.main()
