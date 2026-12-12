"""Regression tests for the expansion-screening-2026-12-12 package."""
from __future__ import annotations

import csv
import importlib.util
import math
import sys
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
PKG_DIR = REPO_ROOT / "research" / "expansion-screening-2026-12-12"
if str(PKG_DIR) not in sys.path:
    sys.path.insert(0, str(PKG_DIR))

import calculo  # noqa: E402
import informe  # noqa: E402

HAS_SCIPY = (
    importlib.util.find_spec("scipy") is not None
    and importlib.util.find_spec("numpy") is not None
)


def _read_csv(name: str) -> list[dict[str, str]]:
    with open(PKG_DIR / name, newline="") as f:
        return list(csv.DictReader(f))


class TestSymmetronParamsAndIdentities(unittest.TestCase):
    """Verify SymmetronParams properties, stdlib-safe imports, and conjunto.csv identities."""

    def test_symmetron_params_properties(self) -> None:
        p = calculo.SymmetronParams(M=0.0001)
        self.assertAlmostEqual(p.v, 1.0 * 0.0001**2, places=20)
        self.assertAlmostEqual(p.b, (1.0 * 0.0001) ** 2, places=20)
        self.assertAlmostEqual(p.mu2, 3 * 0.315 / (0.25**3) / (0.0001**2), places=12)
        self.assertAlmostEqual(
            p.delta_u_over_rho_de,
            p.mu2 * p.v**2 / 12 / 0.685,
            places=20,
        )
        self.assertAlmostEqual(p.k_param(1e-6), 6 * 1e-6 / (0.0001**2), places=12)

    def test_conjunto_exact_scaling_identity(self) -> None:
        rows = _read_csv("conjunto.csv")
        self.assertEqual(len(rows), 10)
        phi_deep = 1e-6
        for row in rows:
            m_val = float(row["M_Mpl"])
            p = calculo.SymmetronParams(M=m_val)
            k_csv = float(row["K"])
            du_csv = float(row["deltaU_rhoDE"])
            self.assertLess(abs(k_csv - p.k_param(phi_deep)) / k_csv, 1e-14)
            self.assertLess(abs(du_csv - p.delta_u_over_rho_de) / du_csv, 1e-14)
            expected_product = (
                3 * p.om * p.beta**2 * phi_deep / (2 * p.ol * p.astar**3)
            )
            rel_err = abs(k_csv * du_csv - expected_product) / expected_product
            self.assertLess(rel_err, 1e-14)


class TestSphereConvergence(unittest.TestCase):
    """Verify coarse vs refined sphere BVP convergence in saved CSVs."""

    def test_esferas_vs_esfera_fina_convergence(self) -> None:
        esferas = _read_csv("esferas.csv")
        esfera_fina = _read_csv("esfera_fina.csv")
        self.assertEqual(len(esfera_fina), 1)
        fine = esfera_fina[0]
        matches = [
            r
            for r in esferas
            if float(r["M_over_Mpl"]) == 0.0003 and float(r["Phi"]) == 1e-6
        ]
        self.assertEqual(len(matches), 1)
        coarse = matches[0]
        for col in ("u_center", "u_R", "u_2R", "Fchi_FN_2R"):
            self.assertLess(abs(float(coarse[col]) - float(fine[col])), 1e-11)

    def test_esferas_b_convergence(self) -> None:
        esferas_b = _read_csv("esferas_B.csv")
        phi_1e6 = [r for r in esferas_b if float(r["Phi"]) == 1e-6]
        self.assertEqual(len(phi_1e6), 2)
        coarse, fine = phi_1e6[0], phi_1e6[1]
        for col in ("u_center", "u_R", "u_2R", "Fchi_FN_2R"):
            self.assertLess(abs(float(coarse[col]) - float(fine[col])), 1e-11)


class TestBackgroundAndProfile(unittest.TestCase):
    """Verify fondo_B.csv monotonicity/crossing and perfil_B_1e-06.csv physics."""

    def test_fondo_b_monotonicity_and_q_crossing(self) -> None:
        rows = _read_csv("fondo_B.csv")
        self.assertEqual(len(rows), 401)
        z_vals = [float(r["zJ"]) for r in rows]
        c_vals = [float(r["C"]) for r in rows]
        self.assertTrue(all(z1 < z2 for z1, z2 in zip(z_vals, z_vals[1:])))
        self.assertTrue(all(c > 0.0 for c in c_vals))

        q_crossings = []
        for r1, r2 in zip(rows, rows[1:]):
            q1, q2 = float(r1["qJ"]), float(r2["qJ"])
            if (q1 <= 0.0 <= q2) or (q2 <= 0.0 <= q1):
                z1, z2 = float(r1["zJ"]), float(r2["zJ"])
                q_crossings.append(z1 - q1 * (z2 - z1) / (q2 - q1))
        self.assertEqual(len(q_crossings), 1)
        self.assertAlmostEqual(q_crossings[0], 0.632316, places=5)

    def test_perfil_b_force_formula_and_exterior_ode_residual(self) -> None:
        perfil = _read_csv("perfil_B_1e-06.csv")
        fondo_b = _read_csv("fondo_B.csv")
        p = calculo.SymmetronParams(M=1e-4)
        phi = 1e-6
        ub = float(fondo_b[0]["chi_over_v"])
        k2 = (p.R * p.href / p.c) ** 2 * p.mu2
        d = p.astar**3

        def f(u: float) -> float:
            return u * (u * u - 1.0 + d * math.exp(0.5 * p.b * u * u))

        f_ub = f(ub)

        for r in perfil:
            x = float(r["r_R"])
            u = float(r["chi_over_v"])
            du_dlnr = float(r["du_dlnr"])
            fc = float(r["Fchi_over_FN"])
            expected = p.b * u * du_dlnr * (1.0 / x**2 if x < 1.0 else x) / phi
            self.assertLess(abs(fc - expected), 1e-15)

        dt = math.log(float(perfil[1]["r_R"]) / float(perfil[0]["r_R"]))
        max_ode_res = 0.0
        for i in range(1, len(perfil) - 1):
            x = float(perfil[i]["r_R"])
            if x > 1.05:
                u = float(perfil[i]["chi_over_v"])
                du_dt = float(perfil[i]["du_dlnr"])
                p_prev = float(perfil[i - 1]["du_dlnr"])
                p_next = float(perfil[i + 1]["du_dlnr"])
                u_tt = (p_next - p_prev) / (2.0 * dt)
                res = abs(u_tt + du_dt - x**2 * k2 * (f(u) - f_ub))
                if res > max_ode_res:
                    max_ode_res = res
        self.assertLess(max_ode_res, 1e-4)


class TestInformeMetrics(unittest.TestCase):
    """Verify informe.extract_report_metrics reproduces exact PDF report figures."""

    def test_extract_report_metrics(self) -> None:
        metrics = informe.extract_report_metrics(PKG_DIR)
        self.assertAlmostEqual(metrics["M_ref"], 0.0001, places=12)
        self.assertEqual(informe._fmt_es(metrics["M_ref"], ".4f"), "0,0001")
        self.assertEqual(informe._fmt_es(metrics["f_dense_pct"], ".3f") + " %", "0,513 %")
        self.assertEqual(informe._fmt_es(metrics["f_shallow_pct"], ".2f") + " %", "190,36 %")
        self.assertEqual(f"{metrics['K_ref']:.0f}", "600")
        self.assertEqual(informe._fmt_sci_es(metrics["du_ref"], 2), "7,36 × 10⁻⁸")
        self.assertEqual(informe._fmt_sci_es(metrics["k_du_product"], 2), "4,41 × 10⁻⁵")
        self.assertAlmostEqual(metrics["z_accel"], 0.632316, places=6)
        self.assertEqual(informe._fmt_es(metrics["z_accel"], ".3f"), "0,632")


class TestLiveSolver(unittest.TestCase):
    """Live solver tests (skipped when scipy/numpy are unavailable)."""

    @unittest.skipUnless(HAS_SCIPY, "scipy required")
    def test_live_cosmology_sphere_and_domain_validation(self) -> None:
        p = calculo.SymmetronParams(M=1e-4)
        ub, _ = calculo.cosmology(p.ol, 2e-6, "", params=p)
        row, _ = calculo.sphere(1e-6, ub, params=p)
        self.assertAlmostEqual(row[0], 1e-4, places=12)
        self.assertAlmostEqual(row[2], 600.0, places=9)
        with self.assertRaises(ValueError):
            calculo.sphere(1e-6, ub, fac=0.01, params=p)


if __name__ == "__main__":
    unittest.main()
