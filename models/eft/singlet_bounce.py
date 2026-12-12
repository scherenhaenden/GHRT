"""Flat O(4) action comparison at fixed f/E_* for the matched heavy singlet.

Run python -m models.eft.singlet_bounce with the scientific dependencies.
The two canonical coordinates here are phi and S, not the clock and switch.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
import math

import numpy as np
from scipy.integrate import simpson, solve_bvp
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh

from .sextic_uv_completion import HeavySingletUVResult, heavy_singlet_uv_completion
from ..vpt_prefactor import extract_bounce_profile


@dataclass(frozen=True)
class SingletBounce:
    coeff: float
    sextic_coeff: float
    delta_b: float
    x0: float
    s0: float
    kinetic_fraction_s: float
    virial_error: float
    max_defect: float
    tail_estimate: float
    radial_modes: tuple[float, float]
    dipole_modes: tuple[float, float]


def _low_modes(r, xx, xs, ss, ell: int) -> tuple[float, float]:
    """Lowest two eigenvalues on a uniform Dirichlet grid, in units E_*^4/f^2.

    Multiplication by r^(3/2) converts the measure to dr. Interleave the
    two fields at each site. A shift below the minimum Hessian eigenvalue
    puts the bottom of the spectrum nearest the shift, including negative modes.
    """
    h = r[1] - r[0]
    kinetic = 2 / h**2 + ((ell + 1)**2 - 0.25) / r**2
    diagonal = np.column_stack((kinetic + xx, kinetic + ss)).ravel()
    cross = np.zeros(len(diagonal) - 1)
    cross[::2] = xs
    radial = np.full(len(diagonal) - 2, -1 / h**2)
    matrix = diags([radial, cross, diagonal, cross, radial], [-2, -1, 0, 1, 2], format="csc")
    shift = np.min((xx + ss - np.hypot(xx - ss, 2 * xs)) / 2) - 0.01
    start = np.random.default_rng(42).standard_normal(len(diagonal))
    values = eigsh(matrix, k=2, sigma=shift, which="LM", v0=start,
                   return_eigenvectors=False, tol=1e-10)
    return tuple(map(float, sorted(values)))


def solve_singlet_bounce(match: HeavySingletUVResult, *, radius: float = 100.0,
                          tol: float = 1e-8, nodes: int = 501,
                          mode_intervals: int = 2000) -> SingletBounce:
    """Integrate both canonical fields. No derivative expansion or retuning of f."""
    if not (0 < match.a < 3 / 16 and match.lambda_phi > 0):
        raise ValueError("Require a metastable sextic seed and a stable bare quartic")
    if not (0 < radius < math.inf and 0 < tol <= 1e-4 and nodes >= 51 and mode_intervals >= 100):
        raise ValueError("Invalid cutoff, tolerance or mesh")
    f = match.f_over_e_star * match.e_star_ev
    ratio4 = match.f_over_e_star**4
    m2 = (match.m_s_ev / f)**2 * ratio4
    mu = (match.mu_s_ev / f) * ratio4
    portal = match.lambda_s_phi * ratio4
    quartic = match.lambda_phi * ratio4
    a = match.a

    def equations(r, fields):
        x, s, dx, ds = fields
        wx = x * (a + quartic * x**2 + mu * s + 0.5 * portal * s**2)
        ws = (m2 + 0.5 * portal * x**2) * s + 0.5 * mu * x**2
        drag = 3 / np.where(r == 0, 1, r)
        return np.array([dx, ds, np.where(r == 0, wx / 4, wx - drag * dx),
                         np.where(r == 0, ws / 4, ws - drag * ds)])

    def boundaries(left, right):
        return np.array([left[2], left[3], right[0], right[1]])

    seed = extract_bounce_profile(a)
    r = np.linspace(0, radius, nodes)
    x = np.interp(r, seed.r_grid, seed.y_grid, right=0)
    dx = np.interp(r, seed.r_grid, seed.yp_grid, right=0)
    denominator = m2 + 0.5 * portal * x**2
    s = -0.5 * mu * x**2 / denominator
    ds = -mu * m2 * x * dx / denominator**2
    sol = solve_bvp(equations, boundaries, r, np.array([x, s, dx, ds]),
                    tol=tol, max_nodes=max(12000, 4 * nodes))
    if not sol.success:
        raise RuntimeError(f"Unresolved singlet bounce: {sol.message}")

    r = np.linspace(0, radius, max(8193, 4 * sol.x.size + 1))
    fields = sol.sol(r)
    x, s, dx, ds = fields
    w = (0.5 * a * x**2 + 0.25 * quartic * x**4 + 0.5 * m2 * s**2
         + 0.5 * mu * s * x**2 + 0.25 * portal * s**2 * x**2)
    if not (np.isfinite(fields).all() and w[0] < -tol and x[0] > 0
            and min(x) > -tol and max(s) < tol and max(dx) < tol):
        raise RuntimeError("The branch is trivial, oscillating or has incorrect orientation")

    def integral(values):
        return 2 * math.pi**2 * float(simpson(r**3 * values, x=r))

    kin_s = integral(0.5 * ds**2)
    kin = kin_s + integral(0.5 * dx**2)
    pot = integral(w)
    coeff = kin + pot
    virial = abs(kin + 2 * pot) / kin
    defect = float(np.max(abs(sol.sol(r, 1) - equations(r, fields))))
    # Finite-ball surface term in the radial scaling identity for Dirichlet data.
    surface = math.pi**2 * radius**4 * (dx[-1]**2 + ds[-1]**2) / (2 * kin)
    if not (coeff > 0 and max(virial, surface) < 1e-5 and defect < 50 * tol):
        raise RuntimeError("Refine mesh or enlarge radius: unresolved tail or virial residual")
    interior = np.linspace(0, radius, mode_intervals + 1)[1:-1]
    xi, si = sol.sol(interior)[:2]
    xx = a + 3 * quartic * xi**2 + mu * si + 0.5 * portal * si**2
    xs = xi * (mu + portal * si)
    ss = m2 + 0.5 * portal * xi**2
    radial = _low_modes(interior, xx, xs, ss, 0)
    dipole = _low_modes(interior, xx, xs, ss, 1)
    return SingletBounce(coeff, seed.action, ratio4 * (coeff - seed.action), float(x[0]),
                          float(s[0]), kin_s / kin, virial, defect, float(surface), radial, dipole)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--a", type=float, default=0.02)
    parser.add_argument("--radius", type=float, default=100.0)
    parser.add_argument("--tol", type=float, default=1e-8)
    parser.add_argument("--nodes", type=int, default=501)
    parser.add_argument("--mode-intervals", type=int, default=2000)
    parser.add_argument("--portal", type=float, default=1.0)
    args = parser.parse_args()
    uv = heavy_singlet_uv_completion(a=args.a, lambda_s_phi=args.portal)
    result = solve_singlet_bounce(uv, radius=args.radius, tol=args.tol, nodes=args.nodes,
                                   mode_intervals=args.mode_intervals)
    print(f"a={uv.a:g} f/E_*={uv.f_over_e_star:.9f} static_error={uv.truncation_error:.6g} "
          f"Z_true={uv.valley_kinetic_true:.7g}")
    print(result)
    print(f"B_sextic={result.sextic_coeff * uv.f_over_e_star**4:.8f} "
          f"B_singlet={result.coeff * uv.f_over_e_star**4:.8f} "
          f"log10(exp(-Delta B))={-result.delta_b / math.log(10):.7g}")


if __name__ == "__main__":
    main()
