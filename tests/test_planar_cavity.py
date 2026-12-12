"""Independent checks of the planar symmetron cavity and its wall matching."""
from __future__ import annotations

import math
import subprocess
import sys
import unittest

from models.screening.planar_cavity import critical_length, solve_planar_cavity


def _rk4_gap(center: float, half_length: float, steps: int = 4000):
    """Independent shooting integration and trapezoidal gap energy."""
    h = half_length / steps
    u, du = center, 0.0
    energy = 0.0

    def density(field, slope):
        return (slope**2 - field**2) / 2 + field**4 / 4

    def accel(field):
        return -field + field**3

    old_energy = density(u, du)
    for _ in range(steps):
        u1, v1 = du, accel(u)
        u2, v2 = du + h*v1/2, accel(u + h*u1/2)
        u3, v3 = du + h*v2/2, accel(u + h*u2/2)
        u4, v4 = du + h*v3, accel(u + h*u3)
        u += h * (u1 + 2*u2 + 2*u3 + u4) / 6
        du += h * (v1 + 2*v2 + 2*v3 + v4) / 6
        new_energy = density(u, du)
        energy += h * (old_energy + new_energy) / 2
        old_energy = new_energy
    return u, du, 2 * energy


class TestPlanarCavity(unittest.TestCase):
    def test_symmetric_and_linear_threshold(self):
        self.assertAlmostEqual(critical_length(1), math.pi/2, places=14)
        self.assertAlmostEqual(critical_length(1e8), math.pi, delta=2.1e-8)
        for gamma in (0.1, 1, 10):
            critical = critical_length(gamma)
            self.assertAlmostEqual(math.tan(critical/2), gamma, places=12)
            for length in (critical/2, critical):
                result = solve_planar_cavity(length, gamma)
                self.assertEqual(result.center, 0)
                self.assertEqual(result.energy, 0)
                self.assertEqual(result.gap_pressure, 0)
                self.assertEqual(result.pressure_relative_to_broken_bulk, -0.25)
                self.assertEqual(result.field_at(5), 0)
                self.assertEqual(result.derivative_at(-5), 0)
            self.assertEqual(solve_planar_cavity(critical, gamma).phase, "critical")

    def test_independent_shooting_matches_both_wall_models(self):
        for nonlinear in (False, True):
            for gamma, length in ((0.1, 1), (1, 2), (1, 5), (10, 4)):
                with self.subTest(nonlinear=nonlinear, gamma=gamma, length=length):
                    result = solve_planar_cavity(length, gamma, nonlinear_wall=nonlinear)
                    u, du, gap_energy = _rk4_gap(result.center, length/2)
                    expected_slope = -u * math.sqrt(gamma**2 + (u*u/2 if nonlinear else 0))
                    self.assertAlmostEqual(u, result.surface, places=8)
                    self.assertAlmostEqual(du, expected_slope, places=8)
                    if nonlinear:
                        mass = math.hypot(gamma, u / math.sqrt(2))
                        # Difference of cubes factored for an independent wall integral.
                        wall_energy = 4/3 * (mass - gamma) * (mass**2 + mass*gamma + gamma**2)
                    else:
                        wall_energy = gamma*u*u
                    self.assertAlmostEqual(gap_energy + wall_energy, result.energy, delta=2e-7)

    def test_profile_satisfies_equations_and_boundary_matching(self):
        for nonlinear in (False, True):
            result = solve_planar_cavity(3, 1, nonlinear_wall=nonlinear, tol=1e-12)
            self.assertGreater(result.center, result.surface)
            self.assertLess(result.center, 1)
            self.assertAlmostEqual(result.field_at(0), result.center, places=14)
            self.assertAlmostEqual(result.field_at(1.5), result.surface, places=14)
            self.assertAlmostEqual(result.derivative_at(1.5), result.surface_slope, places=12)
            h = 1e-3
            for x in (0.2, 0.8, 1.2, 1.8, 3.0):
                with self.subTest(nonlinear=nonlinear, x=x):
                    u = result.field_at(x)
                    second = (result.field_at(x+h) - 2*u + result.field_at(x-h)) / h**2
                    expected = -u + u**3 if x < 1.5 else u + (u**3 if nonlinear else 0)
                    self.assertAlmostEqual(second, expected, delta=5e-5)
                    self.assertAlmostEqual(result.field_at(-x), u, places=14)
                    self.assertAlmostEqual(result.derivative_at(-x), -result.derivative_at(x), places=13)
            self.assertAlmostEqual(result.field_at(100), 0, places=14)

    def test_energy_pressure_relation(self):
        for nonlinear in (False, True):
            for gamma, length in ((0.1, 1.0), (1, 2), (1, 5), (10, 4)):
                with self.subTest(nonlinear=nonlinear, gamma=gamma, length=length):
                    result = solve_planar_cavity(length, gamma, nonlinear_wall=nonlinear, tol=1e-12)
                    h = 2e-4
                    left = solve_planar_cavity(length-h, gamma, nonlinear_wall=nonlinear, tol=1e-12)
                    right = solve_planar_cavity(length+h, gamma, nonlinear_wall=nonlinear, tol=1e-12)
                    numerical = -(right.energy-left.energy)/(2*h)
                    self.assertLess(result.energy, 0)
                    self.assertGreater(result.gap_pressure, 0)
                    self.assertAlmostEqual(numerical, result.gap_pressure, delta=2e-8)
                    self.assertAlmostEqual(result.pressure_relative_to_broken_bulk,
                                           result.gap_pressure - 0.25, places=14)
                    interface_stress = (1 + gamma**2) * result.surface**2 / 2
                    if not nonlinear:
                        interface_stress -= result.surface**4 / 4
                    self.assertAlmostEqual(result.gap_pressure, interface_stress, places=11)
                    # Including the homogeneous broken bulk in the energy
                    # changes the derivative by -1/4 in dimensionless units.
                    bulk_referenced = -((right.energy + (length+h)/4) -
                                        (left.energy + (length-h)/4)) / (2*h)
                    self.assertAlmostEqual(bulk_referenced,
                                           result.pressure_relative_to_broken_bulk, delta=2e-8)

    def test_near_critical_bifurcation_coefficients(self):
        for gamma in (0.01, 0.1, 1.0, 10.0, 100.0):
            critical = critical_length(gamma)
            alpha = math.atan(gamma)
            slope_nonlinear = 1/(2*gamma) + 3*alpha/4 + gamma/(4*(1+gamma**2))
            slope_linear = 3*alpha/4 + gamma*(5+3*gamma**2)/(4*(1+gamma**2)**2)
            for nonlinear, slope in ((True, slope_nonlinear), (False, slope_linear)):
                for delta in (1e-6, 1e-8):
                    with self.subTest(gamma=gamma, nonlinear=nonlinear, delta=delta):
                        result = solve_planar_cavity(critical + delta, gamma, nonlinear_wall=nonlinear)
                        self.assertAlmostEqual(result.center_squared / (delta/slope), 1,
                                               delta=max(3e-6, delta/gamma))

    def test_wall_linearization_is_a_separate_approximation(self):
        nonlinear = solve_planar_cavity(0.12, 0.01)
        linear = solve_planar_cavity(0.12, 0.01, nonlinear_wall=False)
        self.assertAlmostEqual(nonlinear.center, 0.08332, places=4)
        self.assertAlmostEqual(linear.center, 0.91298, places=4)
        self.assertGreater(linear.center, 10 * nonlinear.center)
        # Very heavy walls yield the same pinned-wall limit.
        a = solve_planar_cavity(4, 1e4)
        b = solve_planar_cavity(4, 1e4, nonlinear_wall=False)
        self.assertAlmostEqual(a.center, b.center, places=9)

    def test_exact_csch_wall_tail_and_very_light_wall(self):
        result = solve_planar_cavity(2, 1)
        for distance in (0, 0.1, 1, 10):
            expected = math.sqrt(2) / math.sinh(distance + math.asinh(math.sqrt(2)/result.surface))
            self.assertAlmostEqual(result.field_at(result.length/2 + distance), expected, places=13)

        # Tiny gamma requires resolving u0² far below the initial bisection grid.
        gamma = 1e-100
        critical = critical_length(gamma)
        result = solve_planar_cavity(critical * 1.01, gamma)
        self.assertTrue(math.isfinite(result.center))
        self.assertGreater(result.center, 0)
        self.assertAlmostEqual(result.center / gamma, 0.2004993766, delta=1e-9)
        extremely_close = solve_planar_cavity(math.nextafter(critical, math.inf), gamma)
        self.assertFalse(extremely_close.energy_resolved)

        # A tiny cavity also needs relative, rather than absolute, angular precision.
        gamma = 1e-5
        narrow = solve_planar_cavity(critical_length(gamma) + 1e-8, gamma)
        x = narrow.length / 4
        self.assertAlmostEqual(-narrow.derivative_at(x)/(narrow.center * math.sin(x)), 1, delta=1e-8)

    def test_tolerance_refinement_and_unresolvable_large_width(self):
        coarse = solve_planar_cavity(5, 1, tol=1e-8)
        fine = solve_planar_cavity(5, 1, tol=1e-12)
        self.assertAlmostEqual(coarse.center, fine.center, delta=1e-8)
        self.assertAlmostEqual(coarse.energy, fine.energy, delta=1e-8)
        # A near-saturated center cannot resolve arbitrarily wide gaps at 1e-10.
        with self.assertRaises(RuntimeError):
            solve_planar_cavity(35, 1)

    def test_invalid_inputs(self):
        for length, gamma, tol in ((-1, 1, 1e-10), (1, 0, 1e-10), (math.inf, 1, 1e-10),
                                    (1, math.nan, 1e-10), (1, 1, 0), (1, 1, 1e-15)):
            with self.subTest(length=length, gamma=gamma, tol=tol):
                with self.assertRaises(ValueError):
                    solve_planar_cavity(length, gamma, tol=tol)
        with self.assertRaises(ValueError):
            solve_planar_cavity(2, 1, nonlinear_wall="yes")
        with self.assertRaises(ValueError):
            solve_planar_cavity(2, 1).field_at(math.nan)

    def test_cli(self):
        for extra in ([], ["--linear-wall"]):
            proc = subprocess.run([sys.executable, "-B", "-m", "models.screening.planar_cavity", *extra],
                                  text=True, capture_output=True, check=False)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertIn("phase=symmetric", proc.stdout)
            self.assertIn("phase=broken", proc.stdout)


if __name__ == "__main__":
    unittest.main()
