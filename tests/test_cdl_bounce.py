import math
import unittest

from models.cdl_bounce import (
    OPEN_LIMITATION_NOTE,
    cdl_bounce,
    hawking_moss_diagnostic,
    s4_harmonic_degeneracy,
    thin_wall_quench_eps,
    two_field_hessian,
)
from models.vpt_bounce_scan import bounce as flat_bounce


class TestCDLBounce(unittest.TestCase):
    def test_flat_limit_matches_vpt_bounce_scan(self) -> None:
        a = 0.180
        cdl_res = cdl_bounce(a=a, eps_g=0.0)
        flat_action, flat_radius = flat_bounce(a)
        self.assertAlmostEqual(cdl_res.action, 294129.16, delta=0.1)
        self.assertAlmostEqual(cdl_res.action, flat_action, delta=1e-6)
        self.assertAlmostEqual(cdl_res.radius, flat_radius, delta=1e-8)
        self.assertEqual(cdl_res.max_constraint_residual, 0.0)

    def test_ads_monotonicity_and_thin_wall_convergence(self) -> None:
        # At a = 0.180: monotonic increase B_CDL(eps_g) > B_flat
        flat_180 = cdl_bounce(a=0.180, eps_g=0.0)
        eps_02 = cdl_bounce(a=0.180, eps_g=0.02)
        eps_05 = cdl_bounce(a=0.180, eps_g=0.05)
        self.assertGreater(eps_02.action, flat_180.action)
        self.assertGreater(eps_05.action, eps_02.action)
        self.assertGreater(eps_02.radius, flat_180.radius)
        self.assertGreater(eps_05.radius, eps_02.radius)

        # Near degeneracy a = 0.185: B_CDL/B_flat tracks thin-wall CDL scaling (1 - eps_g/eps_q)^(-2)
        flat_185 = cdl_bounce(a=0.185, eps_g=0.0)
        cdl_185_01 = cdl_bounce(a=0.185, eps_g=0.01)
        cdl_185_03 = cdl_bounce(a=0.185, eps_g=0.03)

        num_ratio_01 = cdl_185_01.action / flat_185.action
        tw_ratio_01 = cdl_185_01.b_tw_cdl / cdl_185_01.b_tw_flat
        self.assertLess(abs(num_ratio_01 / tw_ratio_01 - 1.0), 0.01)

        num_ratio_03 = cdl_185_03.action / flat_185.action
        tw_ratio_03 = cdl_185_03.b_tw_cdl / cdl_185_03.b_tw_flat
        self.assertLess(abs(num_ratio_03 / tw_ratio_03 - 1.0), 0.02)

        # Verify quenching threshold formula
        self.assertGreater(thin_wall_quench_eps(0.180), thin_wall_quench_eps(0.185))

    def test_friedmann_constraint_residual(self) -> None:
        for a, eps_g in ((0.180, 0.02), (0.180, 0.05), (0.185, 0.01), (0.185, 0.03)):
            res = cdl_bounce(a=a, eps_g=eps_g)
            self.assertLess(res.max_constraint_residual, 1e-7)

    def test_two_field_hessian_mixing_instability(self) -> None:
        # Stable case from docs/23 §B: (m_chi^2, m_phi^2, mu^2) = (1, 4, 1)
        pos = two_field_hessian(1.0, 4.0, 1.0)
        self.assertTrue(pos.diagonal_positive_only)
        self.assertGreater(pos.determinant, 0.0)
        self.assertAlmostEqual(pos.determinant, 3.0, places=12)
        self.assertAlmostEqual(pos.lambda_plus, 0.5 * (5.0 + math.sqrt(13.0)), places=12)
        self.assertAlmostEqual(pos.lambda_minus, 0.5 * (5.0 - math.sqrt(13.0)), places=12)
        self.assertFalse(pos.has_negative_mode)

        # Unstable mixing case from docs/23 §B: (m_chi^2, m_phi^2, mu^2) = (1, 4, 3)
        neg = two_field_hessian(1.0, 4.0, 3.0)
        self.assertTrue(neg.diagonal_positive_only)
        self.assertLess(neg.determinant, 0.0)
        self.assertAlmostEqual(neg.determinant, -5.0, places=12)
        self.assertGreater(neg.lambda_plus, 0.0)
        self.assertLess(neg.lambda_minus, 0.0)
        self.assertTrue(neg.has_negative_mode)

    def test_harmonic_cutoff_excludes_zero_and_handles_large_hierarchies(self):
        for n in (1, 2, 20, 10**6):
            hm = hawking_moss_diagnostic(1.0, 3.0, 1.0, -float(n * (n + 3)), 0.0, 0.0)
            self.assertEqual(hm.negative_branch_counts, (0, n))
            self.assertEqual(hm.negative_mode_multiplicity, n * (n + 1)**2 * (n + 2) // 12)

    def test_hawking_moss_and_negative_mode_count(self) -> None:
        # S^4 spherical harmonic degeneracies: l=0 -> 1, l=1 -> 5, l=2 -> 14
        self.assertEqual(s4_harmonic_degeneracy(0), 1)
        self.assertEqual(s4_harmonic_degeneracy(1), 5)
        self.assertEqual(s4_harmonic_degeneracy(2), 14)

        # Case 1: H_B^2 = 2/3, (1, 4, 3) -> lambda_- = (5 - sqrt(45))/2 ~ -0.8541
        # l=0: lambda_0 = -0.8541 < 0 (1 mode); l=1: 4*(2/3) - 0.8541 > 0
        hm1 = hawking_moss_diagnostic(
            v_false=1.0,
            v_barrier=2.0,
            m_pl=1.0,
            m_chi_sq=1.0,
            m_phi_sq=4.0,
            mu_sq=3.0,
        )
        expected_b_hm = 24.0 * math.pi**2 * (1.0 - 0.5)
        self.assertAlmostEqual(hm1.b_hm, expected_b_hm, places=10)
        self.assertAlmostEqual(hm1.h_b_sq, 2.0 / 3.0, places=12)
        self.assertEqual(hm1.negative_branch_counts, (0, 1))
        self.assertEqual(hm1.negative_mode_multiplicity, 1)
        self.assertIn("remain open", hm1.note)
        self.assertEqual(hm1.note, OPEN_LIMITATION_NOTE)

        # Case 2: Steep barrier / smaller H_B^2 so l=1 is also negative (1 + 5 = 6 modes)
        # V_B = 0.3, M_Pl = 1 -> H_B^2 = 0.1; 4 * H_B^2 = 0.4 < 0.8541; l=2: 10 * 0.1 = 1.0 > 0.8541
        hm2 = hawking_moss_diagnostic(
            v_false=0.1,
            v_barrier=0.3,
            m_pl=1.0,
            m_chi_sq=1.0,
            m_phi_sq=4.0,
            mu_sq=3.0,
        )
        self.assertEqual(hm2.negative_branch_counts, (0, 2))
        self.assertEqual(hm2.negative_mode_multiplicity, 6)


if __name__ == "__main__":
    unittest.main()
