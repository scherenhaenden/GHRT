"""Numerical cross-checks with the pinned scientific dependencies."""
from dataclasses import replace
from importlib.util import find_spec
import math
import unittest

HAS_SCIPY = find_spec("scipy") is not None and find_spec("numpy") is not None
if HAS_SCIPY:
    import numpy as np
    from scipy.integrate import quad, simpson, solve_bvp
    from scipy.special import kv
    from scipy.sparse import diags
    from scipy.sparse.linalg import eigsh
    from models.screening.nfw_profile import solve_nfw_profile
    from models.screening.planar_cavity import solve_planar_cavity
    from models.screening.nfw_and_halos import DEFAULT_HALOS, _nfw_fourier_profile, nfw_f

    from models.compact_cdl import REFERENCE, frozen_metric_check, interior_bound, solve_compact_cdl
    from models.eft.sextic_uv_completion import heavy_singlet_uv_completion
    from models.eft.singlet_bounce import solve_singlet_bounce
    from models.two_field_cdl import evolve_open_flrw, w_potential
    from models.vpt_prefactor import compute_one_loop_prefactor, extract_bounce_profile


@unittest.skipUnless(HAS_SCIPY, "requires NumPy and SciPy")
class CompactCDLTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.sol = solve_compact_cdl()

    def test_constraint_poles_and_action(self):
        s = self.sol
        self.assertLess(s.max_constraint, 1e-9)
        self.assertLess(s.max_field_residual, 1e-7)
        self.assertLess(s.max_pole_error, 1e-9)
        self.assertGreater(s.u[0] - s.u[-1], 0.01)
        self.assertGreater(s.x[-1], 0.001)
        self.assertTrue(np.all(s.b[1:-1] > 0))
        self.assertTrue(np.all(np.diff(s.x) < 0))
        self.assertAlmostEqual(s.length, 31.30608695, places=6)
        self.assertAlmostEqual(s.action_coeff, 69.163262, places=5)
        self.assertAlmostEqual(s.trace_action_coeff, s.action_coeff, places=5)
        self.assertLess(s.action_coeff, s.hm_coeff)
        self.assertEqual(s.hm_scalar_negatives, 6)
        self.assertLess(s.barrier.masses_sq[0], 0)
        self.assertGreater(s.daughter.masses_sq[0], 0)

    def test_frozen_metric_is_not_the_constrained_spectrum(self):
        check = frozen_metric_check(self.sol)
        self.assertLess(check.radial, check.dipole)
        self.assertLess(check.dipole, 0)
        self.assertAlmostEqual(check.dipole_identity, -0.00411809, places=7)
        self.assertLess(abs(check.dipole - check.dipole_identity), 3e-7)

    def test_positive_floor_excludes_exit_in_all_three_interiors(self):
        for w0 in (0.1, 0.15, 0.2):
            sol = self.sol if w0 == 0.1 else solve_compact_cdl(replace(REFERENCE, w0=w0))
            bound = interior_bound(sol)
            self.assertAlmostEqual(bound.potential_floor, w0 - 0.061355899222, places=10)
            self.assertLess(bound.potential_floor, sol.daughter.energy)
            self.assertGreater(bound.min_acceleration_over_a, 0.002)
            self.assertLess(bound.max_radiation_over_floor, 0.302)
            # Sample both regions of the analytic envelope, including x^2 > 5.
            x, u = np.ogrid[-4:4:201j, -6:6:201j]
            self.assertGreaterEqual(w_potential(x, u, sol.params).min(), bound.potential_floor)
            flrw = evolve_open_flrw(sol.x[0], sol.u[0], sol.params, t_max=40)
            for row in flrw.samples:
                v2 = row.x_dot**2 + row.u_dot**2
                self.assertLessEqual(row.w_pot + v2/2, bound.pole_energy + 1e-10)
                self.assertGreaterEqual(sol.params.eps_g * (row.w_pot - v2),
                                        bound.min_acceleration_over_a)
        for kwargs in (dict(w0=0.04), dict(m_u2=0.001), dict(kappa=-0.1)):
            with self.assertRaises(ValueError):
                interior_bound(replace(self.sol, params=replace(REFERENCE, **kwargs)))

    def test_stationary_action_response_to_vacuum_shift(self):
        # On shell only explicit w0 dependence survives. The pole surface terms vanish.
        p = REFERENCE
        dw = 1e-5
        plus, minus = [solve_compact_cdl(replace(p, w0=p.w0 + d)).action_coeff for d in (dw, -dw)]
        numerical = (plus - minus) / (2 * dw)
        predicted = 2 * math.pi**2 * (simpson(self.sol.b**3, x=self.sol.r)
                                     - 4 / (3 * p.eps_g**2 * p.w0**2))
        self.assertAlmostEqual(numerical / predicted, 1, places=6)

    def test_changing_seed_mesh_and_turning_off_coupling(self):
        coarse = solve_compact_cdl(nodes=151, tol=1e-6, seed_radius=4.2)
        self.assertLess(abs(self.sol.action_coeff - coarse.action_coeff), 5e-5)
        self.assertLess(abs(self.sol.length - coarse.length), 1e-6)
        decoupled = solve_compact_cdl(replace(REFERENCE, a_high=0.05, kappa=0))
        self.assertLess(np.max(abs(decoupled.u - REFERENCE.u_f)), 1e-12)
        self.assertGreater(decoupled.action_coeff, self.sol.action_coeff)

    def test_continuation_and_domain(self):
        s = self.sol
        a, b = [evolve_open_flrw(float(s.x[0]), float(s.u[0]), s.params,
                                t_start=t0, t_max=40, dt=0.005) for t0 in (0.001, 0.01)]
        self.assertLess(a.max_constraint_residual, 1e-8)
        self.assertGreater(a.e_folds_accelerated - b.e_folds_accelerated, 2)
        self.assertAlmostEqual(a.e_folds_after_curvature, b.e_folds_after_curvature, places=6)
        self.assertAlmostEqual(a.e_folds_after_curvature, 1.8551, places=4)
        for kwargs in (dict(w0=0), dict(eps_g=0), dict(lam_u=0)):
            with self.assertRaises(ValueError):
                solve_compact_cdl(replace(REFERENCE, **kwargs))
        with self.assertRaises(RuntimeError):
            solve_compact_cdl(seed_height=1e-4)  # tends to the trivial solution


@unittest.skipUnless(HAS_SCIPY, "requires NumPy and SciPy")
class MatchedActionTests(unittest.TestCase):
    def test_singlet_action_is_not_fixed_by_static_match(self):
        uv = heavy_singlet_uv_completion()
        self.assertTrue(uv.uv_valid)
        self.assertAlmostEqual(uv.valley_kinetic_true, 1.523097, places=5)
        fine = solve_singlet_bounce(uv)
        coarse = solve_singlet_bounce(uv, radius=80, nodes=251, tol=1e-6)
        self.assertLess(abs(fine.delta_b - coarse.delta_b), 5e-5)
        self.assertAlmostEqual(fine.delta_b, 34.22901, places=4)
        self.assertLess(fine.virial_error, 1e-7)
        self.assertLess(fine.tail_estimate, 1e-8)
        self.assertGreater(fine.kinetic_fraction_s, 0.05)
        with self.assertRaises(RuntimeError):
            solve_singlet_bounce(uv, radius=12)

    def test_singlet_negative_mode_and_translation_refinement(self):
        uv = heavy_singlet_uv_completion()
        a, b = [solve_singlet_bounce(uv, mode_intervals=n) for n in (1000, 4000)]
        self.assertAlmostEqual(b.radial_modes[0], -0.10631, places=5)
        self.assertLess(abs(a.radial_modes[0] - b.radial_modes[0]), 3e-5)
        self.assertGreater(b.radial_modes[1], 0.02)
        self.assertGreater(b.dipole_modes[1], 0.02)
        self.assertLess(abs(b.dipole_modes[0]), 1e-6)
        self.assertAlmostEqual(a.dipole_modes[0] / b.dipole_modes[0], 16, delta=0.1)

    def test_zero_mode_derivative_from_wronskian(self):
        # Regular l=1 solution = y'/y''(0) ~ A K_2(mr)/r.
        # Its norm follows from Derrick scaling. Compare to the shifted-operator method.
        a = 0.02
        profile = extract_bounce_profile(a, h=0.05)
        y0 = profile.y_grid[0]
        curvature = y0 * (a - y0**2 + y0**4) / 4
        i = min(range(len(profile.r_grid)), key=lambda j: abs(math.sqrt(a) * profile.r_grid[j] - 9))
        r = profile.r_grid[i]
        amplitude = profile.yp_grid[i] * r / (curvature * kv(2, math.sqrt(a) * r))
        norm = 2 * profile.action / (math.pi**2 * curvature**2)
        expected = a * norm / (8 * amplitude)
        actual = compute_one_loop_prefactor(a, l_max=4).r1_prime_zero_removed
        self.assertAlmostEqual(actual / expected, 1.0, places=5)


@unittest.skipUnless(HAS_SCIPY, "requires NumPy and SciPy")
class ScreeningTests(unittest.TestCase):
    def test_planar_cavity_against_independent_two_domain_bvp(self):
        # Solve the second-order equations directly on a two-domain grid.
        # The initial guess is a trigonometric/exponential ansatz, independent
        # of the first-integral solver's returned profile.
        for gamma, length, center_guess in ((1.0, 2.0, 0.6), (0.01, 0.12, 0.08), (10.0, 4.0, 0.75)):
            with self.subTest(gamma=gamma, length=length):
                half = length / 2
                outer_scale = math.log(26) / gamma
                z = np.linspace(0, 1, 401)
                distance = np.expm1(gamma * outer_scale * z) / gamma
                angle = math.atan(gamma)
                surface_guess = center_guess * math.cos(angle)
                outer = surface_guess * np.exp(-gamma * distance) / (
                    1 + surface_guess * distance / math.sqrt(2)
                )
                outer_slope = -outer * (
                    gamma + surface_guess / math.sqrt(2) /
                    (1 + surface_guess * distance / math.sqrt(2))
                )
                initial = np.array([
                    center_guess * np.cos(angle * z),
                    -center_guess * angle * np.sin(angle * z) / half,
                    outer,
                    outer_slope,
                ])

                def equations(grid, state):
                    u_in, du_in, u_out, du_out = state
                    jacobian = np.exp(gamma * outer_scale * grid)
                    return np.array([
                        half * du_in,
                        half * (-u_in + u_in**3),
                        outer_scale * jacobian * du_out,
                        outer_scale * jacobian * (gamma**2 * u_out + u_out**3),
                    ])

                def boundaries(left, right):
                    return np.array([left[1], right[0] - left[2],
                                     right[1] - left[3], right[2]])

                bvp = solve_bvp(equations, boundaries, z, initial, tol=1e-8, max_nodes=30000)
                self.assertTrue(bvp.success, bvp.message)
                result = solve_planar_cavity(length, gamma, tol=1e-12)
                self.assertAlmostEqual(bvp.y[0, 0], result.center, delta=1e-8)
                self.assertAlmostEqual(bvp.y[0, -1], result.surface, delta=1e-8)
                self.assertLess(float(np.max(bvp.rms_residuals)), 1.1e-8)

    def test_planar_cavity_lowest_fluctuation_mode(self):
        # A separate discretization checks the sign change of the lowest
        # normal mode. At the interface grid point, average the one-sided
        # potential values to represent the discontinuity.
        result = solve_planar_cavity(2, 1, tol=1e-12)
        levels = []
        for intervals in (800, 1600):
            grid = np.linspace(-8, 8, intervals + 1)
            h = grid[1] - grid[0]
            x = grid[1:-1]
            profile = np.array([result.field_at(float(point)) for point in x])
            baseline = np.where(np.abs(x) < 1, -1.0, 1.0)
            edge = np.isclose(np.abs(x), 1, rtol=0, atol=1e-12)
            baseline[edge] = 0
            offdiag = np.full(len(x) - 1, -1 / h**2)
            pair = []
            for u2 in (np.zeros_like(profile), profile**2):
                matrix = diags([offdiag, 2 / h**2 + baseline + 3 * u2, offdiag],
                               [-1, 0, 1], format="csc")
                level = eigsh(matrix, k=1, sigma=-1.01, which="LM",
                              v0=np.cos(math.pi * x / 16),
                              return_eigenvectors=False, tol=1e-10)[0]
                pair.append(level)
            self.assertLess(pair[0], -0.2)
            self.assertGreater(pair[1], 0.39)
            levels.append(pair)
        self.assertLess(abs(levels[1][0] - levels[0][0]), 3e-5)
        self.assertLess(abs(levels[1][1] - levels[0][1]), 3e-5)

    def test_field_equation_across_halo_boundary(self):
        for halo, expected in zip(DEFAULT_HALOS, (0.001039666, 0.77452150, 1.79738547)):
            with self.subTest(halo=halo.name):
                result = solve_nfw_profile(halo)
                refined = solve_nfw_profile(halo, x_min=1e-9, tail_lengths=24, nodes=801, tol=1e-9)
                self.assertLess(result.flux_error, 1e-7)
                self.assertLess(refined.flux_error, 1e-7)
                self.assertLess(result.u_inner, result.u_surface)
                self.assertLess(result.u_surface, result.u_2r)
                self.assertAlmostEqual(result.force_2r, expected, places=6)
                self.assertAlmostEqual(result.force_2r, refined.force_2r, places=7)

    def test_fourier_quadrature_against_adaptive_integral(self):
        for q, c in ((1e-6, 25), (0.1, 10), (28, 4)):
            expected = quad(lambda x: math.sin(q*x) / (q * (1+x)**2), 0, c)[0] / nfw_f(c)
            self.assertAlmostEqual(_nfw_fourier_profile(q, 1, c), expected, places=6)
