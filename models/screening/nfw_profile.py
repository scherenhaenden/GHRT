"""Static symmetron around an isolated truncated NFW excess over cosmic density.

Run python -m models.screening.nfw_profile with the scientific dependencies.
"""
from __future__ import annotations

from dataclasses import dataclass
import math

import numpy as np
from scipy.integrate import simpson, solve_bvp

from .nfw_and_halos import DEFAULT_HALOS, NFWHaloSpec, analyze_single_nfw_halo, nfw_f
from .symmetron_sphere import A_STAR_REF, C_KM_S, H_REF_KM_S_MPC, OMEGA_M_REF


@dataclass(frozen=True)
class HaloProfile:
    u_inner: float
    u_surface: float
    u_2r: float
    force_surface: float
    force_2r: float
    mb_r: float
    flux_error: float
    max_residual: float
    shell_proxy: float


def solve_nfw_profile(halo: NFWHaloSpec, m: float = 1e-4, *, beta_v: float = 1.0,
                      x_min: float = 1e-8, tail_lengths: float = 18,
                      nodes: int = 401, tol: float = 1e-7) -> HaloProfile:
    """Two-domain BVP in log(r/R200) with a regular cusp and a Yukawa exterior."""
    if not (0 < m < math.inf and 0 < halo.concentration < math.inf and 0 < beta_v < math.inf
            and 0 < x_min < 1e-3 and 5 <= tail_lengths < math.inf and nodes >= 51 and 0 < tol < 1e-3):
        raise ValueError("Invalid halo, coupling or mesh")
    ref = analyze_single_nfw_halo(halo, m, beta_v=beta_v)
    c, ub = halo.concentration, ref.u_b
    b = (beta_v * m)**2
    d = A_STAR_REF**3
    k2 = (ref.r200_kpc * 1e-3 * H_REF_KM_S_MPC / C_KM_S)**2 * 3 * OMEGA_M_REF / (d * m**2)
    cusp = 2 * ref.phi_vir * c**2 / (m**2 * nfw_f(c))
    if cusp * x_min > 0.01:
        raise ValueError("Resolve the NFW cusp with smaller x_min")

    def coupling(u):
        return np.exp(0.5 * b * u**2)

    def vacuum(u):
        return u * (u**2 - 1 + d * coupling(u))

    mb_r = math.sqrt(k2 * (3 * ub**2 - 1 + d * coupling(ub) * (1 + b * ub**2)))
    xmax = max(2.5, 1 + tail_lengths / mb_r)
    li, lo = -math.log(x_min), math.log(xmax)

    def source(x, u, inner):
        base = k2 * x**2 * (vacuum(u) - vacuum(ub))
        return base + cusp * x * u * coupling(u) / (1 + c * x)**2 if inner else base

    def equations(z, state):
        ui, vi, uo, vo = state
        xi, xo = np.exp(li * (z - 1)), np.exp(lo * z)
        return np.array([li * vi, li * (source(xi, ui, True) - vi),
                         lo * vo, lo * (source(xo, uo, False) - vo)])

    def boundaries(left, right):
        # A finite cusp has nonzero one-sided du/dx. v=du/dln(x) vanishes linearly.
        return np.array([left[1] - cusp * x_min * left[0] * coupling(left[0]) / 2,
                         right[0] - left[2], right[1] - left[3],
                         right[3] + (1 + mb_r * xmax) * (right[2] - ub)])

    z = np.linspace(0, 1, nodes)
    seed = np.zeros((4, nodes))
    seed[0] = seed[2] = ub
    solution = solve_bvp(equations, boundaries, z, seed, tol=tol, max_nodes=16000)
    if not solution.success:
        raise RuntimeError(f"NFW profile unresolved: {solution.message}")
    mesh = np.linspace(0, 1, 8193)
    ui, vi, uo, vo = solution.sol(mesh)
    if min(ui.min(), uo.min()) < -tol or max(ui.max(), uo.max()) > ub + tol:
        raise RuntimeError("Unexpected NFW branch")
    # Integrate (x^2 u_x)' = x^2 source_physical to check the surface derivative.
    x = np.exp(li * (mesh - 1))
    flux = x_min * vi[0] + li * simpson(x * source(x, ui, True), x=mesh)
    error = abs(flux - vo[0])
    if not error < 20 * tol:
        raise RuntimeError("Surface flux mismatch")
    _, _, u2, v2 = solution.sol(math.log(2) / lo)
    return HaloProfile(float(ui[0]), float(uo[0]), float(u2),
                       float(b * uo[0] * vo[0] / ref.phi_vir), float(2 * b * u2 * v2 / ref.phi_vir),
                       mb_r, float(error), float(max(solution.rms_residuals)), ref.q_nfw)


if __name__ == "__main__":
    for spec in DEFAULT_HALOS:
        print(spec.name, solve_nfw_profile(spec))
