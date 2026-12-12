import math
import subprocess
import sys
import unittest
from pathlib import Path

from models.eft.radiative_stability import (
    CASSINI_GAMMA_BOUND,
    GEV_TO_EV,
    HIGGS_DILATON_BETA_PASS_MAX,
    HIGGS_DILATON_XI_PASS_MAX,
    MEV_TO_EV,
    MPL_REDUCED_EV,
    STATUS_EFT_BROKEN,
    STATUS_EXCLUDED_CASSINI,
    STATUS_OPEN,
    STATUS_PASS_NATURAL,
    STATUS_VALID_EFT_TUNED,
    T_RH_MIN_EV,
    audit_conjunto_sweep,
    clock_switch_cross_loop_audit,
    evaluate_g3_status,
    higgs_dilaton_audit,
    pngb_disformal_audit,
    sm_1loop_symmetron_audit,
    sm_supertrace_m4_gev4,
)

ROOT = Path(__file__).resolve().parents[1]


class Sm1LoopSymmetronTests(unittest.TestCase):
    def test_supertrace_dominated_by_top_quark(self):
        str_m4 = sm_supertrace_m4_gev4()
        self.assertLess(str_m4, 0.0)
        expected = (
            -12 * (172.76 ** 4)
            + 6 * (80.377 ** 4)
            + 3 * (91.1876 ** 4)
            + 1 * (125.25 ** 4)
            - 12 * (4.18 ** 4)
            - 4 * (1.777 ** 4)
        )
        self.assertTrue(math.isclose(str_m4, expected, rel_tol=1e-14))

    def test_conjunto_sweep_all_ten_points_valid_eft_tuned(self):
        results = audit_conjunto_sweep()
        self.assertEqual(len(results), 10)
        for row in results:
            self.assertTrue(row.eft_valid)
            self.assertEqual(row.status, STATUS_VALID_EFT_TUNED)
            self.assertGreater(row.delta_ft, 1e50)

    def test_eft_broken_when_cutoff_below_top_mass(self):
        # M = 100 GeV < m_t = 172.76 GeV
        m_over_mpl = 100.0 / 2.435e18
        audit = sm_1loop_symmetron_audit(m_over_mpl=m_over_mpl)
        self.assertFalse(audit.eft_valid)
        self.assertEqual(audit.status, STATUS_EFT_BROKEN)


class HiggsDilatonTests(unittest.TestCase):
    def test_cassini_pass_threshold(self):
        audit = higgs_dilaton_audit(HIGGS_DILATON_XI_PASS_MAX)
        self.assertTrue(audit.passes_cassini)
        self.assertLessEqual(audit.beta_dil, HIGGS_DILATON_BETA_PASS_MAX)
        self.assertLessEqual(audit.abs_gamma_ppn_minus_1, CASSINI_GAMMA_BOUND)
        self.assertEqual(audit.status, STATUS_OPEN)
        self.assertIsNone(audit.delta_ft)

    def test_cassini_excluded_above_threshold(self):
        for xi in (5.76e-6, 1.0e-4, 1.0):
            with self.subTest(xi=xi):
                audit = higgs_dilaton_audit(xi)
                self.assertFalse(audit.passes_cassini)
                self.assertGreater(audit.abs_gamma_ppn_minus_1, CASSINI_GAMMA_BOUND)
                self.assertEqual(audit.status, STATUS_EXCLUDED_CASSINI)


class PngbDisformalTests(unittest.TestCase):
    def test_natural_pass_window(self):
        audit = pngb_disformal_audit(
            f_a_ev=MPL_REDUCED_EV,
            m_dis_ev=1.0e12,  # 1 TeV
            lambda_de_ev=2.24e-3,
            chi_dot_ev2=5.0e-6,
        )
        self.assertTrue(audit.lorentzian_ok)
        self.assertTrue(audit.collider_bbn_safe)
        self.assertAlmostEqual(audit.lorentzian_delta, 1.0, places=12)
        self.assertAlmostEqual(audit.m_chi_ev, (2.24e-3 ** 2) / MPL_REDUCED_EV)
        self.assertEqual(audit.status, STATUS_PASS_NATURAL)
        self.assertIsNone(audit.delta_ft)

    def test_lorentzian_violation_breaks_eft(self):
        audit = pngb_disformal_audit(
            f_a_ev=MPL_REDUCED_EV,
            m_dis_ev=1.0e11,
            lambda_de_ev=2.24e-3,
            chi_dot_ev2=1.0e22,  # chi_dot^2 == M_dis^4 -> Delta == 0
        )
        self.assertFalse(audit.lorentzian_ok)
        self.assertEqual(audit.status, STATUS_EFT_BROKEN)

    def test_illustrative_disformal_scale_cut(self):
        audit = pngb_disformal_audit(
            f_a_ev=MPL_REDUCED_EV,
            m_dis_ev=50.0 * GEV_TO_EV,  # below 100 GeV
            lambda_de_ev=2.24e-3,
            chi_dot_ev2=5.0e-6,
        )
        self.assertFalse(audit.collider_bbn_safe)
        self.assertEqual(audit.status, STATUS_EFT_BROKEN)


class ClockSwitchCrossLoopTests(unittest.TestCase):
    def test_ultralight_chi_tuned_with_mass_ceiling_below_reference(self):
        audit = clock_switch_cross_loop_audit(
            m_chi_ev=1.0e-33,
            m_phi_ev=1.0e7,  # 10 MeV
            chi_c_ev=1.0e-3 * MPL_REDUCED_EV,
            kappa_over_ahigh=1.0,
        )
        expected_shift = (1.0e7 ** 4) / (16.0 * (math.pi ** 2) * ((1.0e-3 * MPL_REDUCED_EV) ** 2))
        self.assertTrue(math.isclose(audit.delta_m_chi2_phi_loop_ev2, expected_shift, rel_tol=1e-12))
        self.assertGreater(audit.delta_ft, 1.0)
        self.assertLess(audit.t_rh_max_natural_ev, T_RH_MIN_EV)
        self.assertFalse(audit.passes_trh_bound)
        self.assertEqual(audit.status, STATUS_VALID_EFT_TUNED)

    def test_small_mass_ceiling_does_not_make_a_lighter_switch_tuned(self):
        audit = clock_switch_cross_loop_audit(1e-33, 1e-6, 1e-3 * MPL_REDUCED_EV, 1)
        self.assertFalse(audit.passes_trh_bound)
        self.assertEqual(audit.status, STATUS_PASS_NATURAL)

    def test_heavy_chi_mass_ceiling_above_reference(self):
        audit = clock_switch_cross_loop_audit(
            m_chi_ev=1.0e-5,
            m_phi_ev=1.0e7,  # 10 MeV
            chi_c_ev=MPL_REDUCED_EV,
            kappa_over_ahigh=1.0,
        )
        self.assertLessEqual(audit.delta_ft, 1.0)
        self.assertGreater(audit.t_rh_max_natural_ev, 5.96 * MEV_TO_EV)
        self.assertTrue(audit.passes_trh_bound)
        self.assertEqual(audit.status, STATUS_PASS_NATURAL)


class UnifiedGateG3AndCliTests(unittest.TestCase):
    def test_evaluate_g3_status_all_outcomes(self):
        self.assertEqual(
            evaluate_g3_status(delta_ft=0.5).status, STATUS_PASS_NATURAL
        )
        self.assertEqual(
            evaluate_g3_status(delta_ft=100.0).status, STATUS_VALID_EFT_TUNED
        )
        self.assertEqual(
            evaluate_g3_status(delta_ft=0.5, eft_valid=False).status, STATUS_EFT_BROKEN
        )
        self.assertEqual(
            evaluate_g3_status(delta_ft=0.0, cassini_ok=False).status, STATUS_EXCLUDED_CASSINI
        )

    def test_evaluate_g3_status_dispatch(self):
        g3 = evaluate_g3_status(architecture="higgs_dilaton", xi=5.75e-6)
        self.assertEqual(g3.status, STATUS_OPEN)
        self.assertEqual(g3.architecture, "higgs_dilaton")

    def test_cli_smoke(self):
        proc = subprocess.run(
            [sys.executable, "-B", "models/eft/radiative_stability.py"],
            cwd=ROOT,
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stderr)
        self.assertIn("VALID_EFT_TUNED", proc.stdout)
        self.assertIn("PASS_NATURAL", proc.stdout)
        self.assertIn("EXCLUDED_CASSINI", proc.stdout)


if __name__ == "__main__":
    unittest.main()
