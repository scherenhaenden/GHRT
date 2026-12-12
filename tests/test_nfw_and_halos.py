"""Tests for models/screening/nfw_and_halos.py (pure stdlib)."""
from __future__ import annotations

import math
from pathlib import Path
import subprocess
import sys
import unittest

from models.screening.nfw_and_halos import (
    DEFAULT_HALOS,
    DEFAULT_M_OVER_MPL_GRID,
    NFWHaloSpec,
    analyze_single_nfw_halo,
    nfw_density,
    nfw_f,
    nfw_g,
    nfw_potential,
    nfw_screening_analysis,
    nonlinear_halo_growth_factor,
    solve_nfw_screening_radius,
)

REPO_ROOT = Path(__file__).resolve().parents[1]


class TestNFWProfileAndLimits(unittest.TestCase):
    """Verify NFW density, potential limits, and root-finding accuracy."""

    def test_potential_limits_and_monotonicity(self) -> None:
        phi_s = 1.9e-6
        rs_kpc = 22.0
        self.assertAlmostEqual(nfw_potential(0.0, phi_s=phi_s, rs_kpc=rs_kpc), phi_s, places=15)

        # Small-x Taylor branch continuity near x = 1e-5
        g_below = nfw_g(9.999e-6)
        g_above = nfw_g(1.0001e-5)
        self.assertAlmostEqual(g_below, g_above, places=8)

        # Strictly decreasing with r and asymptotic ln(x)/x decay
        radii = [0.0, 0.1, 1.0, 10.0, 22.0, 220.0, 2200.0]
        vals = [nfw_potential(r, phi_s=phi_s, rs_kpc=rs_kpc) for r in radii]
        for v0, v1 in zip(vals, vals[1:]):
            self.assertGreater(v0, v1)

        r_far = 1.0e5 * rs_kpc
        expected_far = phi_s * math.log(1.0 + 1.0e5) / 1.0e5
        self.assertAlmostEqual(nfw_potential(r_far, phi_s=phi_s, rs_kpc=rs_kpc), expected_far, places=15)

    def test_nfw_density_asymptotics(self) -> None:
        rho_s = 1.0e7
        rs = 10.0
        # Inner cusp rho ~ r^-1
        self.assertAlmostEqual(
            nfw_density(1.0e-3, rho_s, rs) / nfw_density(1.0e-2, rho_s, rs),
            10.0,
            delta=0.05,
        )
        # Outer envelope rho ~ r^-3
        self.assertAlmostEqual(
            nfw_density(1.0e4, rho_s, rs) / nfw_density(1.0e5, rho_s, rs),
            1000.0,
            delta=2.0,
        )
        self.assertAlmostEqual(nfw_f(1.0e-6), 0.5e-12, places=17)

    def test_screening_radius_root_and_monotonicity(self) -> None:
        dwarf = DEFAULT_HALOS[1]  # Classical Dwarf
        rows = [
            analyze_single_nfw_halo(dwarf, m_val)
            for m_val in DEFAULT_M_OVER_MPL_GRID
        ]
        # r_scr decreases monotonically as M/M_Pl increases
        for r0, r1 in zip(rows, rows[1:]):
            self.assertGreaterEqual(r0.r_scr_kpc, r1.r_scr_kpc)
            self.assertLessEqual(r0.q_nfw, r1.q_nfw)

        # Verify exact root condition Phi_NFW(r_scr) == Phi_crit whenever r_scr > 0
        for r in rows:
            if r.r_scr_kpc > 0.0:
                phi_at_root = nfw_potential(r.r_scr_kpc, phi_s=r.phi_s, rs_kpc=r.rs_kpc)
                self.assertAlmostEqual(phi_at_root / r.phi_crit, 1.0, places=11)


class TestMilkyWayVsDwarfContrast(unittest.TestCase):
    """Verify Milky Way vs. classical dwarf vs. ultra-faint dwarf screening regimes."""

    def test_halo_screening_regimes(self) -> None:
        rows = nfw_screening_analysis()
        by_key = {(r.halo_name, r.M_over_Mpl): r for r in rows}

        # Milky Way is core-screened past R_200 across the entire grid
        for m_val in DEFAULT_M_OVER_MPL_GRID:
            mw = by_key[("Milky Way", m_val)]
            self.assertGreater(mw.r_scr_kpc, mw.r200_kpc)
            self.assertEqual(mw.q_nfw, 0.0)
            self.assertEqual(mw.regime, "core_screened_past_r200")

        # Classical Dwarf at M/M_Pl = 1e-4: NFW cusp partially screens while uniform sphere predicts Q=1
        cd_1e4 = by_key[("Classical Dwarf", 1.0e-4)]
        self.assertEqual(cd_1e4.regime, "partially_screened")
        self.assertGreater(cd_1e4.r_scr_kpc, 0.0)
        self.assertLess(cd_1e4.r_scr_kpc, cd_1e4.r200_kpc)
        self.assertGreater(cd_1e4.q_nfw, 0.0)
        self.assertLess(cd_1e4.q_nfw, 1.0)
        self.assertEqual(cd_1e4.q_uniform_thin_shell, 1.0)

        # Ultra-Faint Dwarf is screened at 1e-5 but completely unscreened for >= 5e-5
        ufd_1e5 = by_key[("Ultra-Faint Dwarf", 1.0e-5)]
        self.assertGreater(ufd_1e5.r_scr_kpc, 0.0)
        for m_val in (5.0e-5, 1.0e-4, 1.4e-4, 3.0e-4):
            ufd = by_key[("Ultra-Faint Dwarf", m_val)]
            self.assertEqual(ufd.r_scr_kpc, 0.0)
            self.assertEqual(ufd.q_nfw, 1.0)
            self.assertEqual(ufd.regime, "unscreened")

    def test_solve_nfw_screening_radius_unscreened_returns_zero(self) -> None:
        self.assertEqual(solve_nfw_screening_radius(phi_s=1.0e-9, rs_kpc=0.2, phi_crit=5.0e-9), 0.0)
        custom = NFWHaloSpec(name="Custom", m200_msun=1.0e10, concentration=12.0)
        res = analyze_single_nfw_halo(custom, 1.0e-4)
        self.assertGreater(res.r200_kpc, 0.0)


class TestNonlinearHaloSuppression(unittest.TestCase):
    """Verify nonlinear halo-model suppression of G_eff(k) and f*sigma8."""

    def test_suppression_at_compton_peak(self) -> None:
        res = nonlinear_halo_growth_factor(M_over_Mpl=1.0e-4)
        self.assertAlmostEqual(res.a_mb_z0_mpc_inv, 24.5324, delta=0.05)

        by_k = {round(p.k_mpc_inv, 2): p for p in res.points}
        p_low = by_k[5.0]
        p_peak = by_k[round(res.a_mb_z0_mpc_inv, 2)]

        # Linear theory gives strong enhancement at k ~ 24.5 Mpc^-1
        self.assertGreater(p_peak.geff_gn_lin, 1.9)
        self.assertGreater(p_peak.fs8_ratio_lin, 2.2)

        # Single-scale halo screening suppresses k < k_unscreen (e.g. k = 5 Mpc^-1)
        self.assertLess(p_low.q_halo_1scale, 0.25)
        self.assertLess(p_low.geff_gn_nl_1scale, 1.01)
        self.assertLess(p_low.fs8_ratio_nl_1scale, 1.02)

        # Halo-model NFW screening strongly suppresses the peak at k ~ 24.5 Mpc^-1
        self.assertLess(p_peak.q_halo_hm, 0.01)
        self.assertLess(p_peak.geff_gn_nl_hm, 1.001)
        self.assertLess(p_peak.fs8_ratio_nl_hm, 1.005)


class TestCLI(unittest.TestCase):
    """Verify CLI execution exits cleanly."""

    def test_cli_exit_zero(self) -> None:
        proc = subprocess.run(
            [sys.executable, "-B", "models/screening/nfw_and_halos.py"],
            cwd=REPO_ROOT,
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stderr)
        self.assertIn("NFW Halo Screening", proc.stdout)
        self.assertIn("Linear vs. Nonlinear Halo-Screened", proc.stdout)


if __name__ == "__main__":
    unittest.main()
