#!/usr/bin/env python3
"""Spherical symmetron screening solvers and Cassini diagnostic (pure stdlib).

Implements three conditional calculations from ``docs/ghrt-aspects-4-5-6-derivations.md``
and ``research/expansion-screening-2026-12-12/`` using only the Python standard library:

1. Spherical cavity threshold (§4): bisection for ``mu_in * cot(mu_in * R_c) = -m_w``.
2. Linear-matched spherical charge (§5): ``chi_R / chi_b``, ``Q_eff_lin``, and
   explicit linearization validity flags.
3. Nonlinear 2-domain radial BVP solver: 2nd-order finite differences in
   ``t = ln(r/R)`` solved via damped Newton-Raphson with a tridiagonal Thomas
   linear solver (exact Jacobian).
4. Idealized Milky Way + Sun vs. Cassini PPN diagnostic (``[BENCHMARK]``).
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
import math
from typing import Sequence

# Physical and cosmological reference constants (Planck 2018 / CODATA)
C_KM_S = 299_792.458
H_REF_KM_S_MPC = 67.4
OMEGA_M_REF = 0.315
A_STAR_REF = 0.25
MPC_IN_M = 3.085_677_581_491_367e22
KPC_IN_M = MPC_IN_M * 1.0e-3
R_SUN_M = 6.957e8
PHI_SUN = 2.12e-6
R_GAL_KPC = 10.0
PHI_GAL = 1.0e-6
CASSINI_GAMMA_BOUND = 2.3e-5


@dataclass(frozen=True)
class CavityThresholdResult:
    """Result of the spherical cavity linear-instability threshold (§4)."""

    R_c: float
    theta: float
    mu_in: float
    m_w: float
    dirichlet_limit: float
    marginal_limit: float
    residual: float


@dataclass(frozen=True)
class LinearMatchedChargeResult:
    """Result of the linear-matched spherical symmetron profile (§5)."""

    chi_b: float
    m_in: float
    m_out: float
    x: float
    y: float
    chi_R_over_chi_b: float
    chi_0_over_chi_b: float
    Q_eff_lin: float
    interior_cubic_ratio: float
    exterior_excursion: float
    interior_linear_valid: bool
    exterior_linear_valid: bool
    is_valid: bool


@dataclass(frozen=True)
class NonlinearSphereResult:
    """Result of the nonlinear 2-domain radial BVP solver."""

    M_over_Mpl: float
    Phi: float
    K: float
    k2: float
    mbR: float
    u_b: float
    u_center: float
    u_R: float
    u_2R: float
    ut_2R: float
    Fchi_FN_2R: float
    unscreened_point_2R: float
    Q_eff_nonlin: float
    Q_mono: float
    max_residual: float
    newton_iters: int
    converged: bool
    x_grid: tuple[float, ...]
    u_grid: tuple[float, ...]


@dataclass(frozen=True)
class CassiniDiagnosticResult:
    """Idealized Milky Way + Sun vs. Cassini PPN benchmark diagnostic."""

    M_over_Mpl: float
    u_b: float
    u_gal_center: float
    u_gal_solar_radius: float
    u_gal_used: float
    Q_eff_sun: float
    beta_eff_sun: float
    gamma_ppn_minus_1_abs: float
    cassini_bound: float
    passes_bound: bool
    assumptions: str


def solve_cavity_threshold(
    mu_in: float,
    m_w: float,
    tol: float = 1.0e-14,
    max_iter: int = 200,
) -> CavityThresholdResult:
    """Solve ``mu_in * cot(mu_in * R_c) = -m_w`` for ``theta = mu_in * R_c`` on ``[pi/2, pi]``.

    Rewrites the matching condition as ``mu_in * cos(theta) + m_w * sin(theta) = 0``,
    which is strictly decreasing on ``[pi/2, pi]`` without a pole at ``theta = pi``.
    """
    if mu_in <= 0.0:
        raise ValueError("mu_in must be positive.")
    if m_w < 0.0:
        raise ValueError("m_w must be non-negative.")

    dirichlet_limit = math.pi / mu_in
    marginal_limit = math.pi / (2.0 * mu_in)

    if m_w == 0.0:
        theta = 0.5 * math.pi
        return CavityThresholdResult(
            R_c=marginal_limit,
            theta=theta,
            mu_in=mu_in,
            m_w=m_w,
            dirichlet_limit=dirichlet_limit,
            marginal_limit=marginal_limit,
            residual=0.0,
        )

    if math.isinf(m_w):
        theta = math.pi
        return CavityThresholdResult(
            R_c=dirichlet_limit,
            theta=theta,
            mu_in=mu_in,
            m_w=m_w,
            dirichlet_limit=dirichlet_limit,
            marginal_limit=marginal_limit,
            residual=0.0,
        )

    lo = 0.5 * math.pi
    hi = math.pi
    for _ in range(max_iter):
        mid = 0.5 * (lo + hi)
        if mid == lo or mid == hi or (hi - lo) <= tol:
            break
        val = mu_in * math.cos(mid) + m_w * math.sin(mid)
        if val > 0.0:
            lo = mid
        elif val < 0.0:
            hi = mid
        else:
            lo = hi = mid
            break

    theta = 0.5 * (lo + hi)
    r_c = theta / mu_in
    sin_t = math.sin(theta)
    if sin_t > 1.0e-15:
        residual = abs(mu_in * math.cos(theta) / sin_t + m_w)
    else:
        residual = abs(mu_in * math.cos(theta) + m_w * sin_t)

    return CavityThresholdResult(
        R_c=r_c,
        theta=theta,
        mu_in=mu_in,
        m_w=m_w,
        dirichlet_limit=dirichlet_limit,
        marginal_limit=marginal_limit,
        residual=residual,
    )


def _x_coth_x(x: float) -> float:
    """Numerically stable ``x * coth(x)`` for ``x >= 0``."""
    if x < 1.0e-4:
        x2 = x * x
        return 1.0 + x2 / 3.0 - (x2 * x2) / 45.0
    if x > 350.0:
        return x
    return x / math.tanh(x)


def _x_coth_x_minus_1(x: float) -> float:
    """Numerically stable ``x * coth(x) - 1`` avoiding cancellation at small ``x``."""
    if x < 1.0e-4:
        x2 = x * x
        return x2 / 3.0 - (x2 * x2) / 45.0 + 2.0 * (x2 * x2 * x2) / 945.0
    return _x_coth_x(x) - 1.0


def compute_linear_matched_charge(
    M: float,
    mu: float,
    lam: float,
    rho_in: float,
    rho_out: float,
    R: float,
) -> LinearMatchedChargeResult:
    """Compute linear-matched spherical symmetron profile and effective charge (§5)."""
    if M <= 0.0 or mu <= 0.0 or lam <= 0.0 or R <= 0.0:
        raise ValueError("M, mu, lam, and R must be positive.")

    m_in_sq = rho_in / (M * M) - mu * mu
    half_m_out_sq = mu * mu - rho_out / (M * M)
    if m_in_sq <= 0.0:
        raise ValueError("Interior density must exceed critical density (rho_in/M^2 > mu^2).")
    if half_m_out_sq <= 0.0:
        raise ValueError("Exterior density must be below critical density (rho_out/M^2 < mu^2).")

    chi_b = math.sqrt(half_m_out_sq / lam)
    m_in = math.sqrt(m_in_sq)
    m_out = math.sqrt(2.0 * half_m_out_sq)
    x = m_in * R
    y = m_out * R

    xcoth = _x_coth_x(x)
    denom = xcoth + y
    chi_R_over_chi_b = (1.0 + y) / denom
    one_minus_ratio = _x_coth_x_minus_1(x) / denom

    if x < 1.0e-4:
        x_over_sinh = 1.0 - (x * x) / 6.0
    elif x > 700.0:
        x_over_sinh = 0.0
    else:
        x_over_sinh = x / math.sinh(x)
    chi_0_over_chi_b = chi_R_over_chi_b * x_over_sinh

    chi_R = chi_R_over_chi_b * chi_b
    q_eff_lin = (3.0 * M * M / (rho_in * R * R)) * math.exp(y) * one_minus_ratio

    interior_cubic_ratio = (lam * chi_R * chi_R) / m_in_sq
    exterior_excursion = one_minus_ratio
    interior_linear_valid = interior_cubic_ratio < 0.1
    exterior_linear_valid = exterior_excursion < 0.2

    return LinearMatchedChargeResult(
        chi_b=chi_b,
        m_in=m_in,
        m_out=m_out,
        x=x,
        y=y,
        chi_R_over_chi_b=chi_R_over_chi_b,
        chi_0_over_chi_b=chi_0_over_chi_b,
        Q_eff_lin=q_eff_lin,
        interior_cubic_ratio=interior_cubic_ratio,
        exterior_excursion=exterior_excursion,
        interior_linear_valid=interior_linear_valid,
        exterior_linear_valid=exterior_linear_valid,
        is_valid=interior_linear_valid and exterior_linear_valid,
    )


def _solve_tridiagonal(
    lower: Sequence[float],
    diag: Sequence[float],
    upper: Sequence[float],
    rhs: Sequence[float],
) -> list[float]:
    """Solve a tridiagonal linear system ``A x = rhs`` via the Thomas algorithm."""
    n = len(diag)
    if n == 0:
        return []
    c_prime = [0.0] * n
    d_prime = [0.0] * n

    if abs(diag[0]) < 1.0e-300:
        raise ZeroDivisionError("Zero pivot at index 0 in tridiagonal solver.")
    c_prime[0] = upper[0] / diag[0]
    d_prime[0] = rhs[0] / diag[0]

    for i in range(1, n):
        denom = diag[i] - lower[i] * c_prime[i - 1]
        if abs(denom) < 1.0e-300:
            raise ZeroDivisionError(f"Zero pivot at index {i} in tridiagonal solver.")
        c_prime[i] = upper[i] / denom if i < n - 1 else 0.0
        d_prime[i] = (rhs[i] - lower[i] * d_prime[i - 1]) / denom

    x = [0.0] * n
    x[n - 1] = d_prime[n - 1]
    for i in range(n - 2, -1, -1):
        x[i] = d_prime[i] - c_prime[i] * x[i + 1]
    return x


def static_minimum_ub(
    M_over_Mpl: float,
    beta_v: float = 1.0,
    a_star: float = A_STAR_REF,
) -> float:
    """Solve ``u^2 - 1 + a_star^3 * exp(B * u^2 / 2) = 0`` for ``u_b in (0, 1)``."""
    b_param = (beta_v * M_over_Mpl) ** 2
    d = a_star ** 3
    lo, hi = 0.0, 1.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        val = mid * mid - 1.0 + d * math.exp(0.5 * b_param * mid * mid)
        if val < 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def _cubic_hermite(
    t_eval: float,
    t0: float,
    t1: float,
    u0: float,
    u1: float,
    ut0: float,
    ut1: float,
) -> tuple[float, float]:
    """Evaluate cubic Hermite interpolant ``(u, du/dt)`` on ``[t0, t1]``."""
    h = t1 - t0
    s = (t_eval - t0) / h
    s2 = s * s
    s3 = s2 * s

    h00 = 2.0 * s3 - 3.0 * s2 + 1.0
    h10 = s3 - 2.0 * s2 + s
    h01 = -2.0 * s3 + 3.0 * s2
    h11 = s3 - s2
    u_val = h00 * u0 + h10 * h * ut0 + h01 * u1 + h11 * h * ut1

    dh00 = (6.0 * s2 - 6.0 * s) / h
    dh10 = 3.0 * s2 - 4.0 * s + 1.0
    dh01 = (-6.0 * s2 + 6.0 * s) / h
    dh11 = 3.0 * s2 - 2.0 * s
    ut_val = dh00 * u0 + dh10 * ut0 + dh01 * u1 + dh11 * ut1
    return u_val, ut_val


def solve_nonlinear_sphere(
    M_over_Mpl: float,
    Phi: float,
    u_b: float | None = None,
    *,
    R_Mpc: float = 0.001,
    beta_v: float = 1.0,
    omega_m: float = OMEGA_M_REF,
    a_star: float = A_STAR_REF,
    h_ref_km_s_mpc: float = H_REF_KM_S_MPC,
    d_local: float | None = None,
    x_min: float = 1.0e-6,
    n_in: int | None = None,
    n_out: int | None = None,
    tol: float = 1.0e-10,
    max_newton: int = 80,
) -> NonlinearSphereResult:
    """Solve the nonlinear 2-domain spherical symmetron BVP in ``t = ln(r/R)``.

    Uses 2nd-order finite differences on uniform ``t``-grids in ``[x_min, 1]`` and
    ``[1, x_max]`` with ``x_max = 1 + 18 / (m_b * R)``, central BC ``u_t(x_min) = 0``,
    continuity of ``(u, u_t)`` at ``x = 1``, and Yukawa Robin BC at ``x_max``.
    """
    if M_over_Mpl <= 0.0 or Phi <= 0.0 or R_Mpc <= 0.0:
        raise ValueError("M_over_Mpl, Phi, and R_Mpc must be positive.")
    if u_b is None:
        u_b = static_minimum_ub(M_over_Mpl=M_over_Mpl, beta_v=beta_v, a_star=a_star)

    b_param = (beta_v * M_over_Mpl) ** 2
    d = a_star ** 3 if d_local is None else d_local
    k2 = (R_Mpc * h_ref_km_s_mpc / C_KM_S) ** 2 * (3.0 * omega_m / (a_star ** 3 * M_over_Mpl ** 2))
    K = 6.0 * Phi / (M_over_Mpl ** 2)

    def coupling_A(u: float) -> float:
        arg = 0.5 * b_param * u * u
        return math.exp(min(arg, 700.0))

    def f_pot(u: float) -> float:
        return u * (u * u - 1.0 + d * coupling_A(u))

    def df_pot(u: float) -> float:
        a_val = coupling_A(u)
        return 3.0 * u * u - 1.0 + d * a_val * (1.0 + b_param * u * u)

    f_ub = f_pot(u_b)
    df_ub = df_pot(u_b)
    if df_ub <= 0.0:
        raise ValueError(f"Exterior effective mass squared must be positive (got f'(u_b)={df_ub}).")

    mbR = math.sqrt(k2 * df_ub)
    x_max = max(1.0 + 18.0 / mbR, 2.5)
    t_min = math.log(x_min)
    t_max = math.log(x_max)
    m_in_eff = math.sqrt(max(k2 * df_pot(0.0) + K, 1.0e-12))

    if n_in is None:
        max_n_in = 16000 if m_in_eff > 30.0 else 6000
        n_in = max(600, min(max_n_in, int(math.ceil(-t_min * max(m_in_eff, 1.0) / 0.05))))
    if n_out is None:
        n_out = max(400, min(2000, int(math.ceil(t_max * max(mbR, 1.0) / 0.05))))

    h1 = -t_min / n_in
    h2 = t_max / n_out
    if h2 >= 2.0:
        raise ValueError("Exterior step h2 must be < 2; increase n_out.")

    n_total = n_in + n_out + 1
    t_grid = [t_min + i * h1 for i in range(n_in)] + [j * h2 for j in range(n_out + 1)]
    x2_grid = [math.exp(2.0 * t) for t in t_grid]
    c_robin = 1.0 + mbR * x_max

    def s_in(idx: int, u: float) -> tuple[float, float]:
        a_val = coupling_A(u)
        f_val = u * (u * u - 1.0 + d * a_val)
        df_val = 3.0 * u * u - 1.0 + d * a_val * (1.0 + b_param * u * u)
        du_a = (1.0 + b_param * u * u) * a_val
        x2 = x2_grid[idx]
        val = x2 * (k2 * (f_val - f_ub) + K * u * a_val)
        dval = x2 * (k2 * df_val + K * du_a)
        return val, dval

    def s_out(idx: int, u: float) -> tuple[float, float]:
        a_val = coupling_A(u)
        f_val = u * (u * u - 1.0 + d * a_val)
        df_val = 3.0 * u * u - 1.0 + d * a_val * (1.0 + b_param * u * u)
        x2 = x2_grid[idx]
        val = x2 * k2 * (f_val - f_ub)
        dval = x2 * k2 * df_val
        return val, dval

    # Linear-matched initial guess to handle large K cleanly without overshoot
    u_R_guess = u_b * (1.0 + mbR) / (_x_coth_x(m_in_eff) + mbR)
    u: list[float] = []
    for i, t in enumerate(t_grid):
        x = math.exp(t)
        if i <= n_in:
            if m_in_eff > 50.0:
                u_guess = u_R_guess * math.exp(-m_in_eff * (1.0 - x)) / max(x, 1.0e-12)
            elif m_in_eff * x < 1.0e-4:
                u_guess = u_R_guess * (m_in_eff / math.sinh(m_in_eff) if m_in_eff > 1.0e-4 else 1.0)
            else:
                u_guess = u_R_guess * math.sinh(m_in_eff * x) / (x * math.sinh(m_in_eff))
        else:
            u_guess = u_b + (u_R_guess - u_b) * math.exp(-mbR * (x - 1.0)) / x
        u.append(max(0.0, u_guess))

    inv_h1_2 = 1.0 / (h1 * h1)
    inv_2h1 = 0.5 / h1
    inv_h2_2 = 1.0 / (h2 * h2)
    inv_2h2 = 0.5 / h2
    w_in = 1.0 / (2.0 + h1)
    w_out = 1.0 / (2.0 - h2)

    def eval_system(u_vec: Sequence[float], need_jac: bool) -> tuple[list[float], list[float], list[float], list[float], float]:
        res = [0.0] * n_total
        low = [0.0] * n_total if need_jac else []
        dia = [0.0] * n_total if need_jac else []
        upp = [0.0] * n_total if need_jac else []

        # Left boundary i = 0 (u_t(t_min) = 0 via ghost point)
        s0, ds0 = s_in(0, u_vec[0])
        res[0] = 2.0 * (u_vec[1] - u_vec[0]) * inv_h1_2 - s0
        if need_jac:
            dia[0] = -2.0 * inv_h1_2 - ds0
            upp[0] = 2.0 * inv_h1_2

        # Strictly interior nodes
        for i in range(1, n_in):
            si, dsi = s_in(i, u_vec[i])
            res[i] = (
                (u_vec[i + 1] - 2.0 * u_vec[i] + u_vec[i - 1]) * inv_h1_2
                + (u_vec[i + 1] - u_vec[i - 1]) * inv_2h1
                - si
            )
            if need_jac:
                low[i] = inv_h1_2 - inv_2h1
                dia[i] = -2.0 * inv_h1_2 - dsi
                upp[i] = inv_h1_2 + inv_2h1

        # Interface node i = n_in (t = 0, x = 1): continuity of u_t
        si_m, dsi_m = s_in(n_in, u_vec[n_in])
        so_p, dso_p = s_out(n_in, u_vec[n_in])
        ut_left = 2.0 * w_in * ((u_vec[n_in] - u_vec[n_in - 1]) / h1 + 0.5 * h1 * si_m)
        ut_right = 2.0 * w_out * ((u_vec[n_in + 1] - u_vec[n_in]) / h2 - 0.5 * h2 * so_p)
        res[n_in] = ut_right - ut_left
        if need_jac:
            low[n_in] = 2.0 * w_in / h1
            dia[n_in] = (
                -2.0 * w_out / h2
                - h2 * w_out * dso_p
                - 2.0 * w_in / h1
                - h1 * w_in * dsi_m
            )
            upp[n_in] = 2.0 * w_out / h2

        # Strictly exterior nodes
        for i in range(n_in + 1, n_total - 1):
            so, dso = s_out(i, u_vec[i])
            res[i] = (
                (u_vec[i + 1] - 2.0 * u_vec[i] + u_vec[i - 1]) * inv_h2_2
                + (u_vec[i + 1] - u_vec[i - 1]) * inv_2h2
                - so
            )
            if need_jac:
                low[i] = inv_h2_2 - inv_2h2
                dia[i] = -2.0 * inv_h2_2 - dso
                upp[i] = inv_h2_2 + inv_2h2

        # Right boundary i = n_total - 1 (Yukawa Robin BC via ghost point)
        last = n_total - 1
        sn, dsn = s_out(last, u_vec[last])
        res[last] = (
            2.0 * (u_vec[last - 1] - u_vec[last]) * inv_h2_2
            - c_robin * (2.0 / h2 + 1.0) * (u_vec[last] - u_b)
            - sn
        )
        if need_jac:
            low[last] = 2.0 * inv_h2_2
            dia[last] = -2.0 * inv_h2_2 - c_robin * (2.0 / h2 + 1.0) - dsn

        norm2 = math.sqrt(sum(r * r for r in res))
        return res, low, dia, upp, norm2

    converged = False
    iters = 0
    res, low, dia, upp, norm2 = eval_system(u, need_jac=True)
    max_res = max(abs(r) for r in res)

    for it in range(1, max_newton + 1):
        if max_res < tol:
            converged = True
            break
        iters = it
        neg_res = [-r for r in res]
        delta = _solve_tridiagonal(low, dia, upp, neg_res)

        alpha = 1.0
        for uk, dk in zip(u, delta):
            if uk + alpha * dk < 0.0 and dk < 0.0:
                alpha = min(alpha, -0.95 * uk / dk)
        alpha = max(alpha, 1.0e-12)

        accepted = False
        for _ in range(30):
            u_try = [uk + alpha * dk for uk, dk in zip(u, delta)]
            res_try, _, _, _, norm2_try = eval_system(u_try, need_jac=False)
            if norm2_try <= (1.0 - 1.0e-4 * alpha) * norm2 or norm2_try < norm2:
                u = u_try
                accepted = True
                break
            alpha *= 0.5
        if not accepted:
            u = [max(0.0, uk + alpha * dk) for uk, dk in zip(u, delta)]

        res, low, dia, upp, norm2 = eval_system(u, need_jac=True)
        max_res = max(abs(r) for r in res)
        if max_res < tol:
            converged = True
            break

    # Interpolate u and u_t at x = 2 (t = ln 2) using cubic Hermite on the exterior grid
    t_2r = math.log(2.0)
    j_idx = min(max(int(t_2r / h2), 0), n_out - 1)
    g0 = n_in + j_idx
    g1 = g0 + 1

    def ext_ut(idx: int) -> float:
        if idx == n_in:
            so_p, _ = s_out(n_in, u[n_in])
            return 2.0 * w_out * ((u[n_in + 1] - u[n_in]) / h2 - 0.5 * h2 * so_p)
        if idx == n_total - 1:
            return -c_robin * (u[idx] - u_b)
        return (u[idx + 1] - u[idx - 1]) * inv_2h2

    u_2r, ut_2r = _cubic_hermite(
        t_2r,
        t_grid[g0],
        t_grid[g1],
        u[g0],
        u[g1],
        ext_ut(g0),
        ext_ut(g1),
    )

    fchi_fn_2r = b_param * u_2r * ut_2r * 2.0 / Phi
    unscreened_point_2r = 2.0 * (beta_v * u_b) ** 2 * (1.0 + 2.0 * mbR) * math.exp(-2.0 * mbR)
    q_eff_nonlin = fchi_fn_2r / unscreened_point_2r if unscreened_point_2r > 0.0 else 0.0
    # Asymptotic monopole charge separates source gradient suppression from local u(2R)/u_b
    q_mono = (b_param * u_b * ut_2r * 2.0 / Phi) / unscreened_point_2r if unscreened_point_2r > 0.0 else 0.0

    return NonlinearSphereResult(
        M_over_Mpl=M_over_Mpl,
        Phi=Phi,
        K=K,
        k2=k2,
        mbR=mbR,
        u_b=u_b,
        u_center=u[0],
        u_R=u[n_in],
        u_2R=u_2r,
        ut_2R=ut_2r,
        Fchi_FN_2R=fchi_fn_2r,
        unscreened_point_2R=unscreened_point_2r,
        Q_eff_nonlin=q_eff_nonlin,
        Q_mono=q_mono,
        max_residual=max_res,
        newton_iters=iters,
        converged=converged,
        x_grid=tuple(math.exp(t) for t in t_grid),
        u_grid=tuple(u),
    )


def run_cassini_diagnostic(
    M_over_Mpl: float = 1.0e-4,
    beta_v: float = 1.0,
    a_star: float = A_STAR_REF,
    solar_gal_fraction: float = 0.8,
) -> CassiniDiagnosticResult:
    """Evaluate idealized Milky Way + Sun nonlinear screening against the Cassini bound.

    1. Solves the nonlinear BVP for an idealized spherical Milky Way halo
       (``R_gal = 10 kpc``, ``Phi_gal = 1e-6``) in the cosmological minimum ``u_b``.
    2. Extracts the ambient galactic field ``u_gal`` at ``solar_gal_fraction * R_gal``
       and embeds the Sun (``R_sun = 6.957e8 m``, ``Phi_sun = 2.12e-6``) in ``u_gal``
       with the local galactic density included in the exterior curvature.
    3. Computes ``|gamma_PPN - 1| = 4 * beta_b * beta_eff_sun / (1 + 2 * beta_b * beta_eff_sun)``
       (linear in ``Q_mono`` because photons couple unscreened with ``beta_b`` while the
       screened Sun sources ``beta_eff_sun = beta_b * Q_mono``) and compares against ``2.3e-5``.
    """
    u_b = static_minimum_ub(M_over_Mpl=M_over_Mpl, beta_v=beta_v, a_star=a_star)
    r_gal_mpc = R_GAL_KPC * 1.0e-3
    gal_sol = solve_nonlinear_sphere(
        M_over_Mpl=M_over_Mpl,
        Phi=PHI_GAL,
        u_b=u_b,
        R_Mpc=r_gal_mpc,
        beta_v=beta_v,
        a_star=a_star,
    )

    # Interpolate galactic field at solar_gal_fraction * R_gal (linear in x)
    u_gal_solar = gal_sol.u_center
    for i in range(len(gal_sol.x_grid) - 1):
        x0, x1 = gal_sol.x_grid[i], gal_sol.x_grid[i + 1]
        if x0 <= solar_gal_fraction <= x1:
            w = (solar_gal_fraction - x0) / (x1 - x0)
            u_gal_solar = (1.0 - w) * gal_sol.u_grid[i] + w * gal_sol.u_grid[i + 1]
            break

    # Local exterior density around the Sun includes the galactic halo excess density
    d_cosmo = a_star ** 3
    d_local = d_cosmo + gal_sol.K / gal_sol.k2
    r_sun_mpc = R_SUN_M / MPC_IN_M

    sun_sol = solve_nonlinear_sphere(
        M_over_Mpl=M_over_Mpl,
        Phi=PHI_SUN,
        u_b=u_gal_solar,
        R_Mpc=r_sun_mpc,
        beta_v=beta_v,
        a_star=a_star,
        d_local=d_local,
    )

    beta_b = beta_v * u_gal_solar
    beta_eff_sun = beta_b * sun_sol.Q_mono
    gamma_ppn_minus_1_abs = (4.0 * beta_b * beta_eff_sun) / (1.0 + 2.0 * beta_b * beta_eff_sun)

    assumptions = (
        "[BENCHMARK / DIAGNOSTIC] Idealized uniform-density spherical Milky Way halo "
        f"(R_gal={R_GAL_KPC} kpc, Phi_gal={PHI_GAL:.1e}, sampled at r={solar_gal_fraction}*R_gal) "
        f"and uniform-density Sun (R_sun={R_SUN_M:.3e} m, Phi_sun={PHI_SUN:.2e}) "
        "in static weak-field approximation; neglects realistic NFW/disk profiles, "
        "local interstellar medium variations, and spacecraft trajectory geometry."
    )

    return CassiniDiagnosticResult(
        M_over_Mpl=M_over_Mpl,
        u_b=u_b,
        u_gal_center=gal_sol.u_center,
        u_gal_solar_radius=u_gal_solar,
        u_gal_used=u_gal_solar,
        Q_eff_sun=sun_sol.Q_mono,
        beta_eff_sun=beta_eff_sun,
        gamma_ppn_minus_1_abs=gamma_ppn_minus_1_abs,
        cassini_bound=CASSINI_GAMMA_BOUND,
        passes_bound=gamma_ppn_minus_1_abs < CASSINI_GAMMA_BOUND,
        assumptions=assumptions,
    )


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="GHRT spherical symmetron screening solvers and Cassini diagnostic (pure stdlib)."
    )
    parser.add_argument("--mass", type=float, default=1.0e-4, help="M / M_Pl (default: 1e-4)")
    parser.add_argument("--phi", type=float, default=1.0e-6, help="Surface Newtonian potential Phi (default: 1e-6)")
    parser.add_argument("--radius-mpc", type=float, default=1.0e-3, help="Sphere radius in Mpc (default: 1e-3 = 1 kpc)")
    parser.add_argument("--skip-cassini", action="store_true", help="Skip the Milky Way + Sun Cassini diagnostic")
    args = parser.parse_args(argv)

    cav = solve_cavity_threshold(mu_in=1.0, m_w=1.0)
    print(f"[Cavity §4] mu_in=1, m_w=1 -> theta={cav.theta:.12f}, R_c={cav.R_c:.12f}, res={cav.residual:.2e}")

    lin = compute_linear_matched_charge(M=1.0, mu=1.0, lam=1.0, rho_in=100.0, rho_out=0.0, R=0.05)
    print(
        f"[Linear §5] x={lin.x:.4f}, y={lin.y:.4f}, chi_R/chi_b={lin.chi_R_over_chi_b:.6f}, "
        f"Q_eff_lin={lin.Q_eff_lin:.6f}, valid={lin.is_valid}"
    )

    nonlin = solve_nonlinear_sphere(M_over_Mpl=args.mass, Phi=args.phi, R_Mpc=args.radius_mpc)
    print(
        f"[Nonlinear BVP] M/Mpl={nonlin.M_over_Mpl:.1e}, Phi={nonlin.Phi:.1e}, "
        f"u_0={nonlin.u_center:.6e}, u_R={nonlin.u_R:.8f}, u_2R={nonlin.u_2R:.8f}, "
        f"Fchi/FN(2R)={nonlin.Fchi_FN_2R:.8e}, Q_eff={nonlin.Q_eff_nonlin:.8e}, "
        f"max_res={nonlin.max_residual:.2e}, iters={nonlin.newton_iters}"
    )

    if not args.skip_cassini:
        cas = run_cassini_diagnostic(M_over_Mpl=args.mass)
        print(
            f"[Cassini Diagnostic] u_gal={cas.u_gal_used:.6e}, Q_eff_sun={cas.Q_eff_sun:.6e}, "
            f"beta_eff_sun={cas.beta_eff_sun:.6e}, |gamma-1|={cas.gamma_ppn_minus_1_abs:.6e} "
            f"(bound {cas.cassini_bound:.1e}, passes={cas.passes_bound})"
        )
        print(cas.assumptions)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
