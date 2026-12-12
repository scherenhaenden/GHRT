"""Unit tests for coupled dynamical reheating, BBN T_RH, and baryogenesis/EDM."""
from __future__ import annotations

import math
from pathlib import Path
import subprocess
import sys
import unittest

from models.reheating_baryogenesis import (
    DE_LIMIT_E_CM,
    _barrzee_loop_g,
    ETA_B_OBS,
    T_RH_BBN_MIN_GEV,
    evaluate_bbn_energy_deficit,
    evaluate_cp_baryogenesis_and_edm,
    solve_coupled_reheating,
)


REPO_ROOT = Path(__file__).resolve().parents[1]


class TestReheatingBaryogenesis(unittest.TestCase):
    def test_bbn_energy_deficit_matches_topic13(self) -> None:
        res = evaluate_bbn_energy_deficit()
        self.assertAlmostEqual(res.rho_r_bbn_over_u_lambda, 1.771318e38, delta=2.0e32)
        self.assertAlmostEqual(res.rho_r_bbn_over_delta_u, 6.236848e40, delta=1.0e36)
        self.assertLess(res.t_budget_u_lambda_mev, 5.96)

    def test_coupled_reheating_hierarchy_and_conservation(self) -> None:
        # High-energy pocket V_parent^(1/4) = 1e9 GeV, perturbative Gamma_phi
        res = solve_coupled_reheating(v_parent_quarter_gev=1.0e9, gamma_phi_gev=1.0e-20)
        self.assertTrue(res.is_perturbative)
        self.assertTrue(res.passes_bbn_t_rh)
        self.assertGreater(res.t_rh_3h_gev, T_RH_BBN_MIN_GEV)
        self.assertGreater(res.t_eq_dynamical_gev, T_RH_BBN_MIN_GEV)
        self.assertGreaterEqual(res.t_max_gev, res.t_rh_3h_gev)
        self.assertGreater(res.t_budget_gev, res.t_max_gev)
        self.assertLess(res.conservation_residual_max, 1.0e-11)

    def test_coupled_reheating_10tev_pocket_passes_bbn(self) -> None:
        res = solve_coupled_reheating(v_parent_quarter_gev=1.0e4, gamma_phi_gev=1.0e-21)
        self.assertTrue(res.is_perturbative)
        self.assertTrue(res.passes_bbn_t_rh)
        self.assertGreaterEqual(res.t_max_gev, res.t_rh_3h_gev)
        self.assertLess(res.conservation_residual_max, 1.0e-11)

    def test_t_max_scales_as_gamma_one_fourth(self) -> None:
        r1 = solve_coupled_reheating(v_parent_quarter_gev=1.0e8, gamma_phi_gev=1.0e-18)
        r2 = solve_coupled_reheating(v_parent_quarter_gev=1.0e8, gamma_phi_gev=1.6e-17)
        # T_max ~ (Gamma_phi * H_init * M_Pl^2)^(1/4) -> 16x Gamma gives 2x T_max
        self.assertAlmostEqual(r2.t_max_gev / r1.t_max_gev, 2.0, places=2)

    def test_baryogenesis_and_barrzee_edm_exclusion_gate(self) -> None:
        # Default point: Benchmark A reaches eta_B; Benchmark B reaches eta_B
        # at Lambda=1 TeV, Im(C_tH)=1.0 but violates HfF+ |d_e| < 4.1e-30 e cm.
        res_excluded = evaluate_cp_baryogenesis_and_edm(im_c_th=1.0, lambda_np_gev=1000.0)
        self.assertTrue(res_excluded.reaches_eta_b_a)
        self.assertTrue(res_excluded.reaches_eta_b_b)
        self.assertGreater(res_excluded.d_e_barrzee_e_cm, DE_LIMIT_E_CM)
        self.assertFalse(res_excluded.passes_edm_bound_b)
        self.assertFalse(res_excluded.jointly_viable_b)

        # Suppressed CP phase passes EDM but fails eta_B under standard kappa_ewbg
        res_edm_safe = evaluate_cp_baryogenesis_and_edm(im_c_th=0.005, lambda_np_gev=1000.0)
        self.assertTrue(res_edm_safe.passes_edm_bound_b)
        self.assertLess(res_edm_safe.d_e_barrzee_e_cm, DE_LIMIT_E_CM)
        self.assertFalse(res_edm_safe.reaches_eta_b_b)

        # Enhanced transport efficiency at higher scale can satisfy both gates
        res_viable = evaluate_cp_baryogenesis_and_edm(
            im_c_th=0.005, lambda_np_gev=1000.0, kappa_ewbg=4.0
        )
        self.assertTrue(res_viable.reaches_eta_b_b)
        self.assertTrue(res_viable.passes_edm_bound_b)
        self.assertTrue(res_viable.jointly_viable_b)
        self.assertAlmostEqual(res_viable.eta_b_b, ETA_B_OBS, delta=0.5 * ETA_B_OBS)

    def test_exact_radiation_like_decay_and_equality_event(self):
        for fraction in (0, 0.1, 0.5):
            r = solve_coupled_reheating(1e4, 1e-12, w_phi=1/3, initial_rad_fraction=fraction)
            tau = math.log(2 * (1 - fraction)) / r.gamma_over_h_init
            n_eq = 0.5 * math.log1p(2 * tau)
            self.assertAlmostEqual(r.n_eq_crossover, n_eq, places=6)
            self.assertAlmostEqual(r.t_eq_dynamical_gev / r.t_budget_gev,
                                   math.exp(-n_eq) * 0.5**0.25, places=6)

    def test_no_pass_on_unreached_extrapolated_temperature(self):
        self.assertFalse(solve_coupled_reheating(max_e_folds=1).passes_bbn_t_rh)
        self.assertFalse(solve_coupled_reheating(1, 1e-10).passes_bbn_t_rh)
        with self.assertRaises(RuntimeError):
            solve_coupled_reheating(max_steps=1)
        with self.assertRaises(ValueError):
            solve_coupled_reheating(g_star=0)

    def test_photon_edm_normalization_and_sign_reversal(self):
        self.assertAlmostEqual(2 * _barrzee_loop_g((163.3 / 126)**2), 2.76362, places=5)
        plus = evaluate_cp_baryogenesis_and_edm()
        minus = evaluate_cp_baryogenesis_and_edm(im_c_th=-1)
        self.assertAlmostEqual(plus.d_e_barrzee_e_cm / plus.tilde_kappa_t / 1e-27, 9.357, places=3)
        self.assertEqual(plus.d_e_barrzee_e_cm, minus.d_e_barrzee_e_cm)
        self.assertEqual(plus.eta_b_b, -minus.eta_b_b)
        self.assertAlmostEqual(plus.d_arg_mt_dz_max_gev * plus.wall_width_gev_inv,
                               16 * plus.delta_theta_t / 27)
        no_wash = evaluate_cp_baryogenesis_and_edm(gamma_wash_over_h=0)
        self.assertAlmostEqual(plus.eta_b_a_ode / no_wash.eta_b_a_ode, -math.expm1(-0.1) / 0.1)

    def test_cli_runs_cleanly(self) -> None:
        proc = subprocess.run(
            [sys.executable, "-B", "models/reheating_baryogenesis.py"],
            cwd=REPO_ROOT,
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stderr)
        self.assertIn("1.771318e+38", proc.stdout)
        self.assertIn("6.236848e+40", proc.stdout)
        self.assertIn("passes >5.96 MeV: True", proc.stdout)


if __name__ == "__main__":
    unittest.main()
