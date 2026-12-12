#!/usr/bin/env python3
"""Two-field gravitational O(4) Coleman-De Luccia bounce and open-FLRW continuation.

Pure Python standard-library implementation of the coupled (chi, phi, b)
Euclidean boundary-value problem (docs/17-gravitational-two-field-bounce.md) and
the Lorentzian k = -1 open-FLRW interior evolution (docs/19-daughter-region-continuation.md).

Dimensionless variables (in units of the transition scale F):
    x = phi / F,   u = chi / F,   eps_g = F^2 / (3 * M_Pl^2),
    r = E_F^2 * xi / F,   b_hat = E_F^2 * b / F,   t_L = E_F^2 * t / F.

Potential:
    W(x, u) = (a_eff(u)/2)*x^2 - x^4/4 + x^6/6
              + w0 + 0.5*m_u2*(u - u_f)^2 + 0.25*lam_u*(u - u_f)^4,
    a_eff(u) = a_high - kappa * u^2.

Note:
    This module computes conditional 2-field Minkowski->AdS (V_F = 0) CDL
    bounces and open-FLRW interior evolutions for the specified potential.
    For compact de Sitter (V_F > 0) candidates see models.compact_cdl.
    The gravitational fluctuation determinant remains open.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
import math
from typing import Sequence

if __package__:
    from .cdl_bounce import cdl_bounce as _one_field_cdl_bounce
else:
    from cdl_bounce import cdl_bounce as _one_field_cdl_bounce


@dataclass(frozen=True)
class TwoFieldParams:
    """Parameters for the dimensionless 2-field (x=phi/F, u=chi/F) potential."""

    a_high: float = 0.18
    kappa: float = 0.02
    u_f: float = 0.5
    m_u2: float = 0.2
    lam_u: float = 0.05
    w0: float = 0.0
    eps_g: float = 0.01

    def __post_init__(self) -> None:
        if not math.isfinite(self.w0):
            raise ValueError("w0 must be finite")
        if self.m_u2 <= 0.0 or not math.isfinite(self.m_u2):
            raise ValueError("m_u2 must be positive and finite")
        if self.lam_u < 0.0 or not math.isfinite(self.lam_u):
            raise ValueError("lam_u must be finite and non-negative")
        if self.eps_g < 0.0 or not math.isfinite(self.eps_g):
            raise ValueError("eps_g must be finite and non-negative")
        if not math.isfinite(self.a_high) or not math.isfinite(self.kappa) or not math.isfinite(self.u_f):
            raise ValueError("a_high, kappa, and u_f must be finite")

    def a_eff(self, u: float) -> float:
        return self.a_high - self.kappa * u * u

    @property
    def a_eff_false(self) -> float:
        return self.a_eff(self.u_f)


def w_potential(x: float, u: float, p: TwoFieldParams) -> float:
    """Dimensionless 2-field potential W(x, u)."""
    a_u = p.a_eff(u)
    x2 = x * x
    du = u - p.u_f
    du2 = du * du
    return (
        x2 * (0.5 * a_u + x2 * (-0.25 + x2 / 6.0))
        + p.w0
        + 0.5 * p.m_u2 * du2
        + 0.25 * p.lam_u * du2 * du2
    )


def dw_dx(x: float, u: float, p: TwoFieldParams) -> float:
    """Partial derivative dW/dx."""
    x2 = x * x
    return x * (p.a_eff(u) + x2 * (-1.0 + x2))


def dw_du(x: float, u: float, p: TwoFieldParams) -> float:
    """Partial derivative dW/du."""
    du = u - p.u_f
    return -p.kappa * u * x * x + p.m_u2 * du + p.lam_u * du * du * du


def d2w_partials(x: float, u: float, p: TwoFieldParams) -> tuple[float, float, float]:
    """Return (W_xx, W_xu, W_uu) at (x, u)."""
    x2 = x * x
    du = u - p.u_f
    w_xx = p.a_eff(u) - 3.0 * x2 + 5.0 * x2 * x2
    w_xu = -2.0 * p.kappa * u * x
    w_uu = -p.kappa * x2 + p.m_u2 + 3.0 * p.lam_u * du * du
    return w_xx, w_xu, w_uu


def _solve_2x2_block_tridiagonal(
    aa: list[list[list[float]]],
    bb: list[list[list[float]]],
    cc: list[list[list[float]]],
    dd: list[list[float]],
) -> list[list[float]]:
    """Solve block-tridiagonal system with 2x2 blocks via Thomas elimination."""
    n = len(dd)

    def inv2(m: list[list[float]]) -> list[list[float]]:
        det = m[0][0] * m[1][1] - m[0][1] * m[1][0]
        if abs(det) < 1e-300:
            raise ZeroDivisionError("Singular 2x2 block in block-Thomas solver")
        inv_det = 1.0 / det
        return [
            [m[1][1] * inv_det, -m[0][1] * inv_det],
            [-m[1][0] * inv_det, m[0][0] * inv_det],
        ]

    def matmul2(m1: list[list[float]], m2: list[list[float]]) -> list[list[float]]:
        return [
            [
                m1[0][0] * m2[0][0] + m1[0][1] * m2[1][0],
                m1[0][0] * m2[0][1] + m1[0][1] * m2[1][1],
            ],
            [
                m1[1][0] * m2[0][0] + m1[1][1] * m2[1][0],
                m1[1][0] * m2[0][1] + m1[1][1] * m2[1][1],
            ],
        ]

    def matvec2(m: list[list[float]], v: list[float]) -> list[float]:
        return [m[0][0] * v[0] + m[0][1] * v[1], m[1][0] * v[0] + m[1][1] * v[1]]

    c_prime: list[list[list[float]]] = [[[0.0, 0.0], [0.0, 0.0]] for _ in range(n)]
    d_prime: list[list[float]] = [[0.0, 0.0] for _ in range(n)]

    b0_inv = inv2(bb[0])
    c_prime[0] = matmul2(b0_inv, cc[0])
    d_prime[0] = matvec2(b0_inv, dd[0])

    for i in range(1, n):
        ac = matmul2(aa[i], c_prime[i - 1])
        denom = [
            [bb[i][0][0] - ac[0][0], bb[i][0][1] - ac[0][1]],
            [bb[i][1][0] - ac[1][0], bb[i][1][1] - ac[1][1]],
        ]
        denom_inv = inv2(denom)
        if i < n - 1:
            c_prime[i] = matmul2(denom_inv, cc[i])
        ad = matvec2(aa[i], d_prime[i - 1])
        rhs_i = [dd[i][0] - ad[0], dd[i][1] - ad[1]]
        d_prime[i] = matvec2(denom_inv, rhs_i)

    sol = [[0.0, 0.0] for _ in range(n)]
    sol[-1] = d_prime[-1]
    for i in range(n - 2, -1, -1):
        cx = matvec2(c_prime[i], sol[i + 1])
        sol[i] = [d_prime[i][0] - cx[0], d_prime[i][1] - cx[1]]
    return sol


@dataclass(frozen=True)
class TwoFieldCDLResult:
    """Result of the coupled 2-field (x=phi/F, u=chi/F, b_hat) O(4) CDL solver."""

    params: TwoFieldParams
    action: float
    radius_x50: float
    x0: float
    u0: float
    u_excursion: float
    max_field_residual: float
    max_constraint_residual: float
    tail_indicator: float
    converged: bool
    r_max: float
    r_grid: tuple[float, ...]
    x_grid: tuple[float, ...]
    u_grid: tuple[float, ...]
    b_grid: tuple[float, ...]


def _integrate_geometry_b(
    x: list[float],
    u: list[float],
    h: float,
    p: TwoFieldParams,
) -> tuple[list[float], list[float], float]:
    """Integrate Euclidean scale factor b(r) and b'(r) for given scalar profiles."""
    n = len(x)
    b = [0.0] * n
    bp = [1.0] * n
    if p.eps_g == 0.0:
        for i in range(n):
            b[i] = i * h
            bp[i] = 1.0
        return b, bp, 0.0

    # Regular Taylor start at r_1 = h
    w0 = w_potential(x[0], u[0], p)
    b[0] = 0.0
    bp[0] = 1.0
    b[1] = h - (p.eps_g * w0 / 6.0) * h ** 3
    bp[1] = 1.0 - 0.5 * p.eps_g * w0 * h * h

    # Leapfrog/Verlet-like 2nd-order coupled integration for b'' = -eps_g * b * (x'^2 + u'^2 + W)
    max_c_res = 0.0
    inv_2h = 0.5 / h
    inv_h2 = 1.0 / (h * h)
    for i in range(1, n - 1):
        xp = (x[i + 1] - x[i - 1]) * inv_2h
        up = (u[i + 1] - u[i - 1]) * inv_2h
        w_val = w_potential(x[i], u[i], p)
        bpp = -p.eps_g * b[i] * (xp * xp + up * up + w_val)
        b[i + 1] = 2.0 * b[i] - b[i - 1] + h * h * bpp
        if b[i + 1] <= 0.0:
            raise RuntimeError("Euclidean geometry collapsed (b <= 0); eps_g too large for AdS bounce.")
        bp[i] = (b[i + 1] - b[i - 1]) * inv_2h
        c_res = abs(bp[i] * bp[i] - 1.0 - p.eps_g * b[i] * b[i] * (0.5 * (xp * xp + up * up) - w_val))
        if c_res > max_c_res:
            max_c_res = c_res
    bp[-1] = (b[-1] - b[-2]) * (1.0 / h) + 0.5 * h * (
        -p.eps_g * b[-1] * (((x[-1] - x[-2]) / h) ** 2 + ((u[-1] - u[-2]) / h) ** 2 + w_potential(x[-1], u[-1], p))
    )
    # Check second-order b'' consistency at interior nodes implicitly via c_res
    _ = inv_h2
    return b, bp, max_c_res


def _seed_one_field_profile(a_eff_f: float, eps_g: float, r_grid: list[float]) -> list[float]:
    """Interpolate the validated 1-field trajectory without losing the central offset."""
    profile: list[tuple[float, float]] = []
    seed = _one_field_cdl_bounce(a_eff_f, eps_g, rmax=max(2500, r_grid[-1]), profile=profile)
    if not seed.radius < r_grid[-1]:
        raise RuntimeError("Seed wall lies outside the domain. Increase r_max.")
    r_vals, y_vals = zip(*profile)
    mass = math.sqrt(a_eff_f)
    r_turn, y_turn = r_vals[-1], y_vals[-1]
    out: list[float] = []
    idx = 0
    for rg in r_grid:
        if rg >= r_turn:
            out.append(y_turn * (r_turn / rg)**1.5 * math.exp(-mass * (rg - r_turn)))
        else:
            while idx + 1 < len(r_vals) and r_vals[idx + 1] < rg:
                idx += 1
            if idx + 1 >= len(r_vals):
                out.append(y_vals[-1])
            else:
                frac = (rg - r_vals[idx]) / (r_vals[idx + 1] - r_vals[idx])
                out.append(y_vals[idx] + frac * (y_vals[idx + 1] - y_vals[idx]))
    return out


def _solve_2field_fixed_kappa(
    p: TwoFieldParams,
    r_grid: list[float],
    x_init: list[float],
    u_init: list[float],
    tol: float = 1e-9,
    max_iters: int = 50,
) -> tuple[list[float], list[float], list[float], list[float], float, float, bool]:
    """Solve coupled (x, u, b) BVP for fixed parameters using damped block-Newton."""
    n = len(r_grid)
    h = r_grid[1] - r_grid[0]
    inv_h2 = 1.0 / (h * h)
    inv_2h = 0.5 / h

    x = list(x_init)
    u = list(u_init)

    def eval_system(
        xv: list[float], uv: list[float], bv: list[float], bpv: list[float]
    ) -> tuple[
        list[list[list[float]]],
        list[list[list[float]]],
        list[list[list[float]]],
        list[list[float]],
        float,
    ]:
        aa = [[[0.0, 0.0], [0.0, 0.0]] for _ in range(n)]
        bb = [[[0.0, 0.0], [0.0, 0.0]] for _ in range(n)]
        cc = [[[0.0, 0.0], [0.0, 0.0]] for _ in range(n)]
        dd = [[0.0, 0.0] for _ in range(n)]
        max_res = 0.0

        # Pole i = 0: 4*Phi''(0) = W_Phi => 8*(Phi_1 - Phi_0)/h^2 - W_Phi = 0
        wx0 = dw_dx(xv[0], uv[0], p)
        wu0 = dw_du(xv[0], uv[0], p)
        wxx0, wxu0, wuu0 = d2w_partials(xv[0], uv[0], p)
        r0_x = 8.0 * inv_h2 * (xv[1] - xv[0]) - wx0
        r0_u = 8.0 * inv_h2 * (uv[1] - uv[0]) - wu0
        dd[0] = [-r0_x, -r0_u]
        bb[0] = [[-8.0 * inv_h2 - wxx0, -wxu0], [-wxu0, -8.0 * inv_h2 - wuu0]]
        cc[0] = [[8.0 * inv_h2, 0.0], [0.0, 8.0 * inv_h2]]
        max_res = max(max_res, abs(r0_x), abs(r0_u))

        for i in range(1, n - 1):
            fric = 3.0 * bpv[i] / bv[i]
            xp = (xv[i + 1] - xv[i - 1]) * inv_2h
            up = (uv[i + 1] - uv[i - 1]) * inv_2h
            xpp = (xv[i + 1] - 2.0 * xv[i] + xv[i - 1]) * inv_h2
            upp = (uv[i + 1] - 2.0 * uv[i] + uv[i - 1]) * inv_h2
            wx = dw_dx(xv[i], uv[i], p)
            wu = dw_du(xv[i], uv[i], p)
            wxx, wxu, wuu = d2w_partials(xv[i], uv[i], p)

            rx = xpp + fric * xp - wx
            ru = upp + fric * up - wu
            dd[i] = [-rx, -ru]
            max_res = max(max_res, abs(rx), abs(ru))

            c_low = inv_h2 - fric * inv_2h
            c_high = inv_h2 + fric * inv_2h
            aa[i] = [[c_low, 0.0], [0.0, c_low]]
            bb[i] = [[-2.0 * inv_h2 - wxx, -wxu], [-wxu, -2.0 * inv_h2 - wuu]]
            cc[i] = [[c_high, 0.0], [0.0, c_high]]

        # Asymptotic false-vacuum Dirichlet BC at r_max: x = 0, u = u_f
        rx_n = xv[-1] - 0.0
        ru_n = uv[-1] - p.u_f
        dd[-1] = [-rx_n, -ru_n]
        bb[-1] = [[1.0, 0.0], [0.0, 1.0]]
        max_res = max(max_res, abs(rx_n), abs(ru_n))
        return aa, bb, cc, dd, max_res

    b, bp, c_res = _integrate_geometry_b(x, u, h, p)
    converged = False
    max_res = math.inf
    for _ in range(max_iters):
        aa, bb, cc, dd, max_res = eval_system(x, u, b, bp)
        if max_res < tol:
            converged = True
            break
        delta = _solve_2x2_block_tridiagonal(aa, bb, cc, dd)
        alpha = 1.0
        accepted = False
        for _ls in range(12):
            xt = [x[i] + alpha * delta[i][0] for i in range(n)]
            ut = [u[i] + alpha * delta[i][1] for i in range(n)]
            try:
                bt, bpt, ct_res = _integrate_geometry_b(xt, ut, h, p)
            except RuntimeError:
                alpha *= 0.5
                continue
            _, _, _, _, trial_res = eval_system(xt, ut, bt, bpt)
            if trial_res < max_res or trial_res < tol:
                x, u, b, bp, c_res = xt, ut, bt, bpt, ct_res
                accepted = True
                break
            alpha *= 0.5
        if not accepted:
            break
    else:
        _, _, _, _, max_res = eval_system(x, u, b, bp)
        converged = max_res < tol

    return x, u, b, bp, max_res, c_res, converged


def solve_two_field_cdl(
    params: TwoFieldParams | None = None,
    *,
    h: float = 0.05,
    r_max: float = 80.0,
    n_homotopy: int = 12,
    tol: float = 1e-9,
) -> TwoFieldCDLResult:
    """Solve the coupled 2-field (x, u, b) O(4) gravitational CDL bounce (V_F = 0 -> AdS).

    Uses homotopy continuation in ``kappa`` from the decoupled 1-field bounce
    (``kappa = 0``, ``u = u_f``) to ``params.kappa``.
    """
    if params is None:
        params = TwoFieldParams()
    if not (0 < h < r_max < math.inf and n_homotopy >= 1 and 0 < tol < 1):
        raise ValueError("Require 0 < h < r_max, n_homotopy >= 1 and 0 < tol < 1")
    if params.w0 != 0.0:
        raise ValueError("Minkowski false-vacuum solver requires w0 == 0.0 (V_F = 0).")
    if params.kappa > 0 and params.lam_u == 0:
        raise ValueError("Unbounded potential along u for sufficiently large x")
    a_fv = params.a_eff_false
    if not 0.0 < a_fv < 3.0 / 16.0:
        raise ValueError(f"False-vacuum effective a_eff(u_f)={a_fv} must lie in (0, 3/16).")

    n_steps = max(20, int(round(r_max / h)))
    h_actual = r_max / n_steps
    r_grid = [i * h_actual for i in range(n_steps + 1)]

    x_cur = _seed_one_field_profile(a_fv, params.eps_g, r_grid)
    u_cur = [params.u_f] * len(r_grid)

    steps_kappa = [0.0] + [params.kappa * (k / n_homotopy) for k in range(1, n_homotopy + 1)]
    if params.kappa == 0.0:
        steps_kappa = [0.0]

    b_cur: list[float] = []
    bp_cur: list[float] = []
    max_f_res = math.inf
    max_c_res = math.inf
    converged = False

    for k_val in steps_kappa:
        # Keep false-vacuum a_eff(u_f) = a_fv fixed during homotopy by adjusting a_high_k
        a_high_k = a_fv + k_val * params.u_f * params.u_f
        p_k = TwoFieldParams(
            a_high=a_high_k,
            kappa=k_val,
            u_f=params.u_f,
            m_u2=params.m_u2,
            lam_u=params.lam_u,
            w0=params.w0,
            eps_g=params.eps_g,
        )
        x_cur, u_cur, b_cur, bp_cur, max_f_res, max_c_res, converged = _solve_2field_fixed_kappa(
            p_k, r_grid, x_cur, u_cur, tol=tol
        )
        if not converged:
            raise RuntimeError(f"2-field CDL Newton solver did not converge at kappa={k_val:.4g} (res={max_f_res:.3e})")
        if x_cur[0] <= 0.0 or min(x_cur) < -1e-8:
            raise RuntimeError(f"2-field CDL branch crossed zero (x0={x_cur[0]:.4f}, min_x={min(x_cur):.3e}); not a nodeless decay saddle.")

    # Compute boundary-matched Euclidean action difference free of 1/eps_g cancellation:
    # B = 2*pi^2 * int [ b^3*(0.5*(x'^2 + u'^2) + W) - eps_g * b^5 * (W - 0.5*(x'^2+u'^2))^2 / (1 + b')^2 ] dr
    integrand = [0.0] * len(r_grid)
    inv_2h = 0.5 / h_actual
    for i in range(1, len(r_grid)):
        if i < len(r_grid) - 1:
            xp = (x_cur[i + 1] - x_cur[i - 1]) * inv_2h
            up = (u_cur[i + 1] - u_cur[i - 1]) * inv_2h
        else:
            xp = (x_cur[-1] - x_cur[-2]) / h_actual
            up = (u_cur[-1] - u_cur[-2]) / h_actual
        kin = 0.5 * (xp * xp + up * up)
        w_val = w_potential(x_cur[i], u_cur[i], params)
        b_i = b_cur[i]
        bp_i = bp_cur[i]
        grav_sub = params.eps_g * (b_i ** 5) * ((w_val - kin) ** 2) / ((1.0 + bp_i) ** 2)
        integrand[i] = (b_i ** 3) * (kin + w_val) - grav_sub

    action = 2.0 * math.pi ** 2 * sum(
        0.5 * h_actual * (integrand[i] + integrand[i + 1]) for i in range(len(r_grid) - 1)
    )

    if not (math.isfinite(action) and action > 0 and w_potential(x_cur[0], u_cur[0], params) < 0):
        raise RuntimeError("Invalid noncompact action or central energy. Check branch and cutoff.")

    # Dirichlet values alone cannot distinguish a resolved tail from a wall
    # pinned to the box. Compare the scale of the boundary derivative terms to B.
    end_x = (x_cur[-1] - x_cur[-2]) / h_actual
    end_u = (u_cur[-1] - u_cur[-2]) / h_actual
    tail = math.pi**2 * b_cur[-1]**3 * (
        end_x**2 / math.sqrt(a_fv) + end_u**2 / math.sqrt(params.m_u2)
    ) / action
    if not tail < 1e-4:
        raise RuntimeError(f"Unresolved outer tail ({tail:.3g}). Increase r_max.")
    if not max_c_res < 1e-4:
        raise RuntimeError(f"Unresolved constraint ({max_c_res:.3g}). Refine the radial mesh.")

    # Half-amplitude radius for x
    target_x = 0.5 * x_cur[0]
    radius_x50 = math.nan
    for i in range(len(r_grid) - 1):
        if x_cur[i] >= target_x > x_cur[i + 1]:
            frac = (x_cur[i] - target_x) / (x_cur[i] - x_cur[i + 1])
            radius_x50 = r_grid[i] + frac * h_actual
            break

    u_exc = max(abs(uv - params.u_f) for uv in u_cur)
    return TwoFieldCDLResult(
        params=params,
        action=action,
        radius_x50=radius_x50,
        x0=x_cur[0],
        u0=u_cur[0],
        u_excursion=u_exc,
        max_field_residual=max_f_res,
        max_constraint_residual=max_c_res,
        tail_indicator=tail,
        converged=converged,
        r_max=r_max,
        r_grid=tuple(r_grid),
        x_grid=tuple(x_cur),
        u_grid=tuple(u_cur),
        b_grid=tuple(b_cur),
    )


@dataclass(frozen=True)
class OpenFLRWSample:
    """Single time sample along the k = -1 Lorentzian daughter-interior evolution."""

    t: float
    a: float
    a_dot: float
    hubble: float
    x: float
    x_dot: float
    u: float
    u_dot: float
    w_pot: float
    constraint_residual: float


@dataclass(frozen=True)
class OpenFLRWResult:
    """Result of the Lorentzian k = -1 open-FLRW interior continuation (docs/19)."""

    outcome: str
    e_folds_accelerated: float
    e_folds_after_curvature: float
    t_final: float
    a_final: float
    max_constraint_residual: float
    samples: tuple[OpenFLRWSample, ...]


def evolve_open_flrw(
    x0: float,
    u0: float,
    params: TwoFieldParams,
    *,
    t_start: float = 1.0e-3,
    t_max: float = 20.0,
    dt: float = 2.0e-3,
    n_output: int = 200,
) -> OpenFLRWResult:
    """Evolve coupled open-FLRW (k=-1) interior from regular pole data (x0, u0).

    Follows docs/19-daughter-region-continuation.md §3-4 using regular Taylor
    series at ``t_start`` and fixed-step RK4 integration while monitoring the
    open Friedmann constraint ``(a_dot/a)^2 - 1/a^2 - eps_g * (0.5*(u_dot^2+x_dot^2) + W)``.
    """
    if not all(map(math.isfinite, (x0, u0, t_start, t_max, dt))):
        raise ValueError("Require finite initial fields and integration times")
    if t_start <= 0.0 or t_max <= t_start or dt <= 0.0:
        raise ValueError("Require 0 < t_start < t_max and dt > 0.")

    w_0 = w_potential(x0, u0, params)
    wx_0 = dw_dx(x0, u0, params)
    wu_0 = dw_du(x0, u0, params)

    # Regular series at t = t_start (docs/19 §3)
    t = t_start
    t2 = t * t
    t3 = t2 * t
    a = t + (params.eps_g * w_0 / 6.0) * t3
    a_dot = 1.0 + (0.5 * params.eps_g * w_0) * t2
    x = x0 - (wx_0 / 8.0) * t2
    x_dot = -(wx_0 / 4.0) * t
    u = u0 - (wu_0 / 8.0) * t2
    u_dot = -(wu_0 / 4.0) * t

    def derivs(st: tuple[float, float, float, float, float, float]) -> tuple[float, float, float, float, float, float]:
        a_v, ad_v, x_v, xd_v, u_v, ud_v = st
        h_v = ad_v / a_v
        w_v = w_potential(x_v, u_v, params)
        wx_v = dw_dx(x_v, u_v, params)
        wu_v = dw_du(x_v, u_v, params)
        add_v = -params.eps_g * a_v * (xd_v * xd_v + ud_v * ud_v - w_v)
        xdd_v = -3.0 * h_v * xd_v - wx_v
        udd_v = -3.0 * h_v * ud_v - wu_v
        return (ad_v, add_v, xd_v, xdd_v, ud_v, udd_v)

    def constraint_res(st: tuple[float, float, float, float, float, float]) -> float:
        a_v, ad_v, x_v, xd_v, u_v, ud_v = st
        w_v = w_potential(x_v, u_v, params)
        return abs((ad_v / a_v) ** 2 - 1.0 / (a_v * a_v) - params.eps_g * (0.5 * (xd_v * xd_v + ud_v * ud_v) + w_v))

    state = (a, a_dot, x, x_dot, u, u_dot)
    n_total = max(1, int(math.ceil((t_max - t_start) / dt)))
    stride = max(1, n_total // max(1, n_output - 1))

    samples: list[OpenFLRWSample] = []
    max_c_res = constraint_res(state)
    outcome = "OPEN_EXPANDING"
    e_folds = 0.0
    e_folds_after_curvature = 0.0

    def margins(st):
        a_v, _, x_v, xd_v, u_v, ud_v = st
        v2 = xd_v**2 + ud_v**2
        w = w_potential(x_v, u_v, params)
        # a'' > 0 and scalar energy term > 1/a^2, respectively.
        return params.eps_g * (w - v2), params.eps_g * a_v**2 * (0.5 * v2 + w) - 1

    def positive_interval(start, end):
        if start > 0 and end > 0:
            return 0.0, 1.0
        if start <= 0 and end <= 0:
            return 0.0, 0.0
        zero = start / (start - end)
        return (0.0, zero) if start > 0 else (zero, 1.0)

    def record(t_val: float, st: tuple[float, float, float, float, float, float], c_r: float) -> None:
        samples.append(
            OpenFLRWSample(
                t=t_val,
                a=st[0],
                a_dot=st[1],
                hubble=st[1] / st[0],
                x=st[2],
                x_dot=st[3],
                u=st[4],
                u_dot=st[5],
                w_pot=w_potential(st[2], st[4], params),
                constraint_residual=c_r,
            )
        )

    record(t, state, max_c_res)

    for step_idx in range(1, n_total + 1):
        h_step = min(dt, t_max - t)
        if h_step <= 0.0:
            break
        k1 = derivs(state)
        s2 = tuple(state[j] + 0.5 * h_step * k1[j] for j in range(6))
        k2 = derivs(s2)  # type: ignore[arg-type]
        s3 = tuple(state[j] + 0.5 * h_step * k2[j] for j in range(6))
        k3 = derivs(s3)  # type: ignore[arg-type]
        s4 = tuple(state[j] + h_step * k3[j] for j in range(6))
        k4 = derivs(s4)  # type: ignore[arg-type]

        next_state = tuple(
            state[j] + (h_step / 6.0) * (k1[j] + 2.0 * k2[j] + 2.0 * k3[j] + k4[j])
            for j in range(6)
        )
        if not all(map(math.isfinite, next_state)):
            raise RuntimeError("Nonfinite open-FLRW state. Check parameters and refine dt.")
        previous = state
        t += h_step
        state = next_state  # type: ignore[assignment]

        if state[0] <= 0.0 or state[1] <= 0.0:
            outcome = "TURNAROUND"
            c_r = constraint_res(state) if state[0] > 0.0 else max_c_res
            max_c_res = max(max_c_res, c_r)
            if state[0] > 0.0:
                record(t, state, c_r)
            break

        c_r = constraint_res(state)
        max_c_res = max(max_c_res, c_r)

        # Sum separate intervals, interpolating sign changes within a step.
        accel0, density0 = margins(previous)
        accel1, density1 = margins(state)
        left, right = positive_interval(accel0, accel1)
        low, high = positive_interval(density0, density1)
        dn = math.log(state[0] / previous[0])
        e_folds += (right - left) * dn
        e_folds_after_curvature += max(0.0, min(high, right) - max(low, left)) * dn

        if step_idx % stride == 0 or t >= t_max - 1e-12:
            record(t, state, c_r)

    if outcome == "OPEN_EXPANDING" and margins(state)[0] > 0:
        outcome = "ACCELERATING_AT_END"

    return OpenFLRWResult(
        outcome=outcome,
        e_folds_accelerated=e_folds,
        e_folds_after_curvature=e_folds_after_curvature,
        t_final=t,
        a_final=state[0],
        max_constraint_residual=max_c_res,
        samples=tuple(samples),
    )


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--a-high", type=float, default=0.18)
    parser.add_argument("--kappa", type=float, default=0.02)
    parser.add_argument("--u-f", type=float, default=0.5)
    parser.add_argument("--eps-g", type=float, default=0.005)
    parser.add_argument("--h", type=float, default=0.05)
    parser.add_argument("--r-max", type=float, default=120.0)
    parser.add_argument("--t-max", type=float, default=20.0)
    args = parser.parse_args(argv)

    p = TwoFieldParams(
        a_high=args.a_high,
        kappa=args.kappa,
        u_f=args.u_f,
        eps_g=args.eps_g,
    )
    print(f"[DERIVATION] Coupled 2-field CDL bounce (a_eff_false={p.a_eff_false:.6f}, kappa={p.kappa}, eps_g={p.eps_g})")
    res = solve_two_field_cdl(p, h=args.h, r_max=args.r_max)
    print(
        f"CDL 2-field: B/(F/E_F)^4={res.action:.6g}, R50_x={res.radius_x50:.4f}, "
        f"x0={res.x0:.6f}, u0={res.u0:.6f}, max|u-u_f|={res.u_excursion:.3e}, "
        f"field_res={res.max_field_residual:.3e}, constr_res={res.max_constraint_residual:.3e}, "
        f"tail_indicator={res.tail_indicator:.3e}"
    )

    flrw = evolve_open_flrw(res.x0, res.u0, p, t_max=args.t_max)
    print(
        f"Open-FLRW continuation: outcome={flrw.outcome}, t_final={flrw.t_final:.4f}, "
        f"a_final={flrw.a_final:.4e}, N_accel={flrw.e_folds_accelerated:.4f}, "
        f"N_accel_after_curvature={flrw.e_folds_after_curvature:.4f}, "
        f"max_constr_res={flrw.max_constraint_residual:.3e}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
