import math
import subprocess
import sys
import unittest
from pathlib import Path

from models.eft import (
    PERTURBATIVE_UNITARITY_LAMBDA4,
    analyze_sextic_eft,
    calibrate_eft_valid_window,
    conformal_factor,
    frame_transformed_cutoff,
    heavy_singlet_uv_completion,
)

ROOT = Path(__file__).resolve().parents[1]


class SexticEFTDiagnosticsTests(unittest.TestCase):
    def test_exact_identity_and_analytic_formulas(self):
        for a in (0.005, 0.02, 0.10, 0.18):
            for f_over_e in (0.2, 1.0, 1.5, 3.0):
                with self.subTest(a=a, f_over_e=f_over_e):
                    diag = analyze_sextic_eft(a, f_over_e)
                    expected_ratio = math.sqrt(a / 6.0) * diag.lambda_4
                    self.assertTrue(
                        math.isclose(
                            diag.m_false_over_lambda6,
                            expected_ratio,
                            rel_tol=1e-13,
                        )
                    )
                    self.assertTrue(
                        math.isclose(
                            diag.lambda_4,
                            1.0 / (f_over_e ** 4),
                            rel_tol=1e-14,
                        )
                    )
                    self.assertTrue(
                        math.isclose(
                            diag.lambda_6_over_e_star,
                            math.sqrt(6.0) * (f_over_e ** 3),
                            rel_tol=1e-14,
                        )
                    )
                    self.assertTrue(
                        math.isclose(diag.g_star ** 2, diag.lambda_4, rel_tol=1e-14)
                    )

    def test_status_classification_regimes(self):
        # Valid regime: small mass-to-cutoff ratios and perturbative couplings.
        valid = analyze_sextic_eft(0.020, 1.469)
        self.assertEqual(valid.status, "EFT_VALID")
        self.assertTrue(valid.unitarity_satisfied)
        self.assertLess(valid.m_true_over_lambda6, 0.3)
        self.assertLess(valid.m_false_over_lambda6, 0.3)
        self.assertLess(valid.y_true, 1.0)

        self.assertEqual(calibrate_eft_valid_window((0.08,))[0].eft.status, "EFT_MARGINAL")

        # Marginal regime: 0.3 <= max(m/Lambda_6) < 1.0 and perturbative.
        marginal = analyze_sextic_eft(0.100, 0.924)
        self.assertEqual(marginal.status, "EFT_MARGINAL")
        self.assertTrue(marginal.unitarity_satisfied)
        self.assertGreaterEqual(marginal.m_true_over_lambda6, 0.3)
        self.assertLess(marginal.m_true_over_lambda6, 1.0)

        # Broken by mass/cutoff ratio and unitarity bound.
        broken = analyze_sextic_eft(0.180, 0.177)
        self.assertEqual(broken.status, "EFT_BROKEN")
        self.assertFalse(broken.unitarity_satisfied)
        self.assertGreater(broken.lambda_4, PERTURBATIVE_UNITARITY_LAMBDA4)

    def test_invalid_inputs_raise_value_error(self):
        with self.assertRaises(ValueError):
            analyze_sextic_eft(0.0, 1.0)
        with self.assertRaises(ValueError):
            analyze_sextic_eft(0.25, 1.0)
        with self.assertRaises(ValueError):
            analyze_sextic_eft(0.02, -1.0)
        with self.assertRaises(ValueError):
            analyze_sextic_eft(0.02, 1.0, e_star_ev=0.0)


class ThickWallCalibrationTests(unittest.TestCase):
    def test_calibrated_valid_and_broken_endpoints(self):
        points = {pt.a: pt for pt in calibrate_eft_valid_window(a_values=(0.020, 0.100, 0.180))}

        p_valid = points[0.020]
        self.assertAlmostEqual(p_valid.c_bounce, 61.3386, places=3)
        self.assertAlmostEqual(p_valid.f_over_e_star, 1.469, places=2)
        self.assertAlmostEqual(p_valid.eft.lambda_4, 0.215, places=2)
        self.assertAlmostEqual(p_valid.eft.m_false_over_lambda6, 0.0124, places=3)
        self.assertAlmostEqual(p_valid.eft.m_true_over_lambda6, 0.120, places=2)
        self.assertEqual(p_valid.eft.status, "EFT_VALID")

        p_marginal = points[0.100]
        self.assertEqual(p_marginal.eft.status, "EFT_MARGINAL")

        p_broken = points[0.180]
        self.assertEqual(p_broken.eft.status, "EFT_BROKEN")
        self.assertGreater(p_broken.eft.m_false_over_lambda6, 1.0)
        self.assertGreater(p_broken.eft.lambda_4, (4.0 * math.pi) ** 2)


class HeavySingletUVCompletionTests(unittest.TestCase):
    def test_uv_matching_and_truncation_error(self):
        uv = heavy_singlet_uv_completion(a=0.020)
        diag = analyze_sextic_eft(uv.a, uv.f_over_e_star, e_star_ev=uv.e_star_ev)

        self.assertTrue(uv.uv_valid)
        self.assertGreater(uv.m_s_ev, diag.m_true_ev)
        self.assertGreater(uv.m_s_ev, diag.m_false_ev)
        self.assertLess(uv.m_phi_over_m_s, 0.3)
        self.assertLess(uv.m_true_over_m_s, 0.3)
        self.assertLess(uv.expansion_param_true, 0.05)
        self.assertLess(uv.truncation_error, 0.05)

        # Verify exact c_6 = lambda_{S,phi} mu_S^2 / (8 M_S^4) > 0 and c_6/2 = 1/Lambda_6^2.
        expected_c6 = uv.lambda_s_phi * (uv.mu_s_ev ** 2) / (8.0 * (uv.m_s_ev ** 4))
        self.assertTrue(math.isclose(uv.c6_ev_minus2, expected_c6, rel_tol=1e-13))
        self.assertTrue(
            math.isclose(0.5 * uv.c6_ev_minus2, 1.0 / (uv.lambda_6_ev ** 2), rel_tol=1e-13)
        )

        # Verify dV/dS = 0 at S_eq(phi_true).
        dv_ds = (
            (uv.m_s_ev ** 2 + 0.5 * uv.lambda_s_phi * (uv.phi_true_ev ** 2))
            * uv.s_eq_true_ev
            + 0.5 * uv.mu_s_ev * (uv.phi_true_ev ** 2)
        )
        self.assertAlmostEqual(dv_ds, 0.0, places=18)


class FrameInvarianceTests(unittest.TestCase):
    def test_dimensionless_cutoff_ratios_are_frame_invariant(self):
        diag = analyze_sextic_eft(0.020, 1.469)
        m_scale = 5.0 * diag.f_ev
        for chi in (0.0, 0.5 * diag.f_ev, diag.y_true * diag.f_ev, 2.0 * diag.f_ev):
            with self.subTest(chi=chi):
                a_chi = conformal_factor(chi, m_scale)
                lambda_j = frame_transformed_cutoff(diag.lambda_6_ev, chi, m_scale)
                self.assertTrue(
                    math.isclose(lambda_j, diag.lambda_6_ev / a_chi, rel_tol=1e-15)
                )
                m_false_j = diag.m_false_ev / a_chi
                m_true_j = diag.m_true_ev / a_chi
                self.assertTrue(
                    math.isclose(
                        m_false_j / lambda_j,
                        diag.m_false_over_lambda6,
                        rel_tol=1e-14,
                    )
                )
                self.assertTrue(
                    math.isclose(
                        m_true_j / lambda_j,
                        diag.m_true_over_lambda6,
                        rel_tol=1e-14,
                    )
                )


class CLISmokeTests(unittest.TestCase):
    def test_cli_runs_cleanly(self):
        proc = subprocess.run(
            [sys.executable, "-B", "models/eft/sextic_uv_completion.py"],
            cwd=ROOT,
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stderr)
        self.assertIn("EFT_VALID", proc.stdout)
        self.assertIn("EFT_BROKEN", proc.stdout)
        self.assertIn("uv_valid=True", proc.stdout)


if __name__ == "__main__":
    unittest.main()
