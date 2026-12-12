"""Unit tests for models/unified_action.py (U-GHRT)."""

import math
import subprocess
import sys
import unittest

from models.unified_action import (
    M_PL_GEV,
    XI_CASSINI_MAX,
    bianchi_exchange_residual,
    compare_symmetron_vs_unified,
    dilaton_conformal_factor,
    dilaton_scale_m_star,
    disformal_flrw,
    eom_phi_ddot,
    kinetic_matrix_eigenvalues,
    portal_response,
    vpt_potential,
)


class TestUnifiedAction(unittest.TestCase):
    def test_kinetic_eigenvalues_positive_and_no_ghost(self) -> None:
        chi_vev = M_PL_GEV / math.sqrt(XI_CASSINI_MAX)
        res = kinetic_matrix_eigenvalues(
            xi=XI_CASSINI_MAX,
            chi_val=chi_vev,
            m_pl=M_PL_GEV,
            d_disformal=0.0,
            x_kin=0.0,
            c_conf=1.0,
        )
        self.assertGreater(res.eigenvalues[0], 0.0)
        self.assertGreater(res.eigenvalues[1], 0.0)
        self.assertGreater(res.eigenvalues[0], res.eigenvalues[1])
        self.assertTrue(res.no_ghost)
        self.assertTrue(res.lorentzian)
        self.assertAlmostEqual(res.delta, 1.0, places=12)
        self.assertAlmostEqual(res.c_s_squared, 1.0, places=12)

    def test_kinetic_singular_inputs_raise(self) -> None:
        with self.assertRaises(ValueError):
            kinetic_matrix_eigenvalues(0.0, 1.0, M_PL_GEV, 0.0, 0.0, 1.0)
        with self.assertRaises(ValueError):
            kinetic_matrix_eigenvalues(XI_CASSINI_MAX, 0.0, M_PL_GEV, 0.0, 0.0, 1.0)
        with self.assertRaises(ValueError):
            kinetic_matrix_eigenvalues(XI_CASSINI_MAX, 1.0, M_PL_GEV, 0.0, 0.0, 0.0)

    def test_disformal_lorentzian_domain_vs_breakdown(self) -> None:
        chi_vev = M_PL_GEV / math.sqrt(XI_CASSINI_MAX)
        # Subluminal Lorentzian domain: 2 D X / C = 0.25 -> Delta = 0.75 > 0
        res_ok = kinetic_matrix_eigenvalues(
            xi=XI_CASSINI_MAX,
            chi_val=chi_vev,
            m_pl=M_PL_GEV,
            d_disformal=0.25,
            x_kin=0.5,
            c_conf=1.0,
        )
        self.assertTrue(res_ok.lorentzian)
        self.assertTrue(res_ok.no_ghost)
        self.assertAlmostEqual(res_ok.delta, 0.75, places=12)
        self.assertEqual(res_ok.matter_cone_squared, res_ok.delta)
        self.assertGreater(res_ok.c_s_squared, 0.0)
        self.assertLess(res_ok.c_s_squared, 1.0)

        # Degenerate boundary: 2 D X / C = 1.0 -> Delta = 0.0
        res_deg = kinetic_matrix_eigenvalues(
            xi=XI_CASSINI_MAX,
            chi_val=chi_vev,
            m_pl=M_PL_GEV,
            d_disformal=1.0,
            x_kin=0.5,
            c_conf=1.0,
        )
        self.assertFalse(res_deg.lorentzian)
        self.assertFalse(res_deg.no_ghost)
        self.assertAlmostEqual(res_deg.delta, 0.0, places=12)

        # Super-critical signature flip: 2 D X / C = 1.5 -> Delta = -0.5 < 0
        res_bad = kinetic_matrix_eigenvalues(
            xi=XI_CASSINI_MAX,
            chi_val=chi_vev,
            m_pl=M_PL_GEV,
            d_disformal=1.5,
            x_kin=0.5,
            c_conf=1.0,
        )
        self.assertFalse(res_bad.lorentzian)
        self.assertFalse(res_bad.no_ghost)
        self.assertLess(res_bad.delta, 0.0)
        self.assertLess(res_bad.c_s_squared, 0.0)

    def test_bianchi_exchange_cancellation_in_flrw(self) -> None:
        m_star = dilaton_scale_m_star(XI_CASSINI_MAX, M_PL_GEV)
        alpha = 1.0 / m_star
        t_sm = -1.2e-47
        phi_dot = 2.5e-42
        v_phi = -1.0e-68
        hubble = 1.44e-42

        phi_ddot = eom_phi_ddot(alpha, t_sm, phi_dot, v_phi, hubble)
        res = bianchi_exchange_residual(alpha, t_sm, phi_dot, v_phi, phi_ddot, hubble)
        self.assertTrue(res.conserved)
        scale = max(abs(res.div_t_scal), abs(res.div_t_sm))
        self.assertLess(abs(res.total_residual) / scale, 1e-14)

        # Order-1 units check as well
        phi_ddot_unit = eom_phi_ddot(0.1, -1.5, 0.4, 0.25, 0.7)
        res_unit = bianchi_exchange_residual(0.1, -1.5, 0.4, 0.25, phi_ddot_unit, 0.7)
        self.assertTrue(res_unit.conserved)
        self.assertLess(abs(res_unit.total_residual), 1e-14)

        # Violating EOM breaks conservation
        res_viol = bianchi_exchange_residual(0.1, -1.5, 0.4, 0.25, phi_ddot_unit + 0.05, 0.7)
        self.assertFalse(res_viol.conserved)
        self.assertGreater(abs(res_viol.total_residual), 1e-3)

    def test_exchange_and_disformal_gradient_counterexample(self):
        data = dict(alpha=0.1, c=1, velocity=0.5, rho=2, pressure=1, hubble=0.7, slope=0.25)
        conformal = disformal_flrw(d=0, **data)
        self.assertAlmostEqual(conformal.source, 0.1)
        self.assertAlmostEqual(conformal.clock_speed_squared, 1)
        coupled = disformal_flrw(d=1, **data)
        self.assertEqual(coupled.delta, 0.75)
        self.assertGreater(coupled.clock_kinetic, 0)
        self.assertAlmostEqual(coupled.clock_speed_squared, -1 / 11)
        self.assertLess(abs(coupled.residual), 1e-14)
        with self.assertRaises(ValueError):
            disformal_flrw(d=4, **data)
        with self.assertRaises(ValueError):
            disformal_flrw(d=-1, **data)
        self.assertFalse(bianchi_exchange_residual(1e-21, -1e-47, 1e-42, 0, 0, 0).conserved)

    def test_clock_principal_parts_from_matter_action(self):
        # Direct directional second variations along delta psi = -D v w/(C Delta) delta sigma.
        c, d, v, w, potential = 1.25, 0.8, 0.5, 0.9, 0.04
        delta = 1 - d * v**2 / c
        rho_j = w**2 / (2 * c * delta) + potential
        p_j = rho_j - 2 * potential
        result = disformal_flrw(alpha=0.2, c=c, d=d, velocity=v,
                                rho=c**2 * rho_j / math.sqrt(delta),
                                pressure=c**2 * p_j * math.sqrt(delta), hubble=0.6, slope=-0.4)
        self.assertLess(abs(result.residual), 1e-14)
        mix = d * v * w / (c * delta)

        def action(dt, ds):
            u, g, t, z = v + dt, ds, w - mix * dt, -mix * ds
            root = math.sqrt(1 - d * (u*u - g*g) / c)
            return (0.5 * (u*u - g*g) + 0.5 * c * root * (t*t - z*z)
                    + 0.5 * d / root * (u*t - g*z)**2 - c*c * root * potential)

        h = 1e-4
        temporal = (action(h, 0) + action(-h, 0) - 2 * action(0, 0)) / h**2
        spatial = (action(0, h) + action(0, -h) - 2 * action(0, 0)) / h**2
        self.assertAlmostEqual(temporal, result.clock_kinetic, places=6)
        self.assertAlmostEqual(-spatial, result.clock_gradient, places=6)

    def test_broken_portal_mass_and_density_response(self):
        params = dict(scale=10, scalar_mass=0.1, vev0=3, higgs_mass=2, portal=0.05)
        # Differentiate the independent Einstein mass, with a fixed Yukawa.
        def log_mass(x):
            return x**2 / 200 + math.log(3 * math.sqrt(1 - 0.05 * x**2 / 4))
        h = 1e-5
        q = portal_response(chi=2, **params)
        self.assertAlmostEqual(q.dlog_mass, (log_mass(2+h) - log_mass(2-h))/(2*h), places=9)
        params["portal"] = q.coupling_for_cancellation
        self.assertLess(abs(portal_response(chi=h, **params).dlog_mass / h), 1e-12)
        self.assertAlmostEqual(q.max_untuned_coupling * 3**2 / 2, 0.1**2)
        with self.assertRaises(ValueError):
            portal_response(chi=11, **params)

    def test_symmetron_vs_unified_comparison(self) -> None:
        comp = compare_symmetron_vs_unified(m_over_mpl=1e-4)
        self.assertAlmostEqual(comp.symmetron_bare_l, 0.685, places=6)
        self.assertAlmostEqual(comp.symmetron_q0_at_l0, 0.50, places=6)
        self.assertAlmostEqual(comp.symmetron_delta_ft / 1e52, 4.265, places=3)
        second = compare_symmetron_vs_unified(m_over_mpl=3e-4)
        self.assertAlmostEqual(comp.symmetron_delta_ft / second.symmetron_delta_ft, 1.0)
        self.assertEqual(comp.symmetron_status, "VALID_EFT_TUNED")

        self.assertLessEqual(comp.unified_xi_max, 5.75e-6)
        self.assertAlmostEqual(comp.unified_a_eff, 0.020, places=6)
        self.assertAlmostEqual(comp.unified_f_over_ef, 1.469, places=6)
        self.assertLess(comp.unified_m_true_over_lambda6, 0.2)
        self.assertEqual(comp.unified_status, "NATURALNESS_OPEN + STATIC_EFT_VALID")

    def test_conformal_factor_and_vpt_potential(self) -> None:
        self.assertAlmostEqual(dilaton_conformal_factor(0.0, XI_CASSINI_MAX), 1.0, places=12)
        self.assertAlmostEqual(vpt_potential(0.0), 0.0, places=12)

    def test_cli_exit_zero(self) -> None:
        proc = subprocess.run(
            [sys.executable, "-B", "models/unified_action.py"],
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stderr)
        self.assertIn("U-GHRT Unified Action Diagnostic", proc.stdout)
        self.assertIn("no_ghost=True", proc.stdout)
        self.assertIn("conserved=True", proc.stdout)


if __name__ == "__main__":
    unittest.main()
