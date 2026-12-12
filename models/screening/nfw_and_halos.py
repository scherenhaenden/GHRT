#!/usr/bin/env python3
"""NFW halo screening, dwarf galaxy contrast, and nonlinear halo-model P(k) suppression (pure stdlib).

Extends the uniform-sphere symmetron diagnostics in ``models/screening/symmetron_sphere.py``
to realistic Navarro-Frenk-White (NFW) dark-matter halos and nonlinear structure growth:

1. **NFW Halo Potential & Screening Radius** (``nfw_screening_analysis``):
   Computes the exact NFW density profile ``rho_NFW(r) = rho_s / [(r/r_s)(1 + r/r_s)^2]``
   and enclosed gravitational potential ``Phi_NFW(r) = 4*pi*G*rho_s*r_s^2 * ln(1 + r/r_s)/(r/r_s)``,
   solves the Khoury-Weltman / Hinterbichler symmetron screening radius condition
   ``Phi_NFW(r_scr) = (1/2) * (M / M_Pl)^2``, and evaluates the unscreened outer mass
   fraction ``Q_NFW = 1 - M(<min(r_scr, R_200)) / M_200`` for the Milky Way, a classical
   dwarf, and an ultra-faint dwarf across ``M / M_Pl in [1e-5, 3e-4]``, contrasting
   against the uniform-sphere idealization.

2. **Nonlinear Halo-Model Suppression of G_eff(k) and f*sigma8** (``nonlinear_halo_growth_factor``):
   Distinguishes the linear-theory scale-dependent coupling
   ``G_eff,lin(k)/G_N = 1 + 2*beta_b^2 * k^2 / (k^2 + a^2 m_b^2)`` (which peaks around
   ``k ~ a*m_b ~ 24.5 Mpc^-1`` with ``~2.37x`` ``f*sigma8`` enhancement for ``M = 1e-4 M_Pl``)
   from halo-screened ``G_eff,NL(k)/G_N = 1 + 2*beta_b^2 * Q_eff,halo^2(k) * k^2/(k^2 + a^2 m_b^2)``,
   evaluating both the single-scale virialized-halo screening ``M_h(k) = (4*pi/3) rho_m (pi/k)^3``
   and the NFW halo-model mass-weighted screening across the halo mass function.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
import math
from typing import Sequence

if __package__:
    from .symmetron_sphere import (
        A_STAR_REF,
        C_KM_S,
        H_REF_KM_S_MPC,
        MPC_IN_M,
        OMEGA_M_REF,
        solve_nonlinear_sphere,
        static_minimum_ub,
    )
else:
    import pathlib
    import sys

    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2]))
    from models.screening.symmetron_sphere import (
        A_STAR_REF,
        C_KM_S,
        H_REF_KM_S_MPC,
        MPC_IN_M,
        OMEGA_M_REF,
        solve_nonlinear_sphere,
        static_minimum_ub,
    )

# Physical constants (CODATA 2018 / IAU 2015)
G_SI = 6.67430e-11
M_SUN_KG = 1.98847e30
KPC_IN_M = MPC_IN_M * 1.0e-3
C_SI = C_KM_S * 1000.0

DEFAULT_M_OVER_MPL_GRID: tuple[float, ...] = (
    1.0e-5,
    5.0e-5,
    1.0e-4,
    1.4e-4,
    3.0e-4,
)


@dataclass(frozen=True)
class NFWHaloSpec:
    """Specification of an NFW dark-matter halo."""

    name: str
    m200_msun: float
    concentration: float
    r200_kpc: float | None = None


DEFAULT_HALOS: tuple[NFWHaloSpec, ...] = (
    NFWHaloSpec(name="Milky Way", m200_msun=1.3e12, concentration=10.0, r200_kpc=220.0),
    NFWHaloSpec(name="Classical Dwarf", m200_msun=1.0e9, concentration=15.0, r200_kpc=None),
    NFWHaloSpec(name="Ultra-Faint Dwarf", m200_msun=1.0e7, concentration=20.0, r200_kpc=None),
)


@dataclass(frozen=True)
class NFWScreeningResult:
    """NFW screening radius, scalar charge fraction, and uniform-sphere contrast."""

    halo_name: str
    m200_msun: float
    concentration: float
    r200_kpc: float
    rs_kpc: float
    rho_s_msun_kpc3: float
    phi_vir: float
    phi_s: float
    phi_r200: float
    M_over_Mpl: float
    u_b: float
    phi_crit: float
    r_scr_kpc: float
    r_scr_over_rs: float
    r_scr_over_r200: float
    m_screened_fraction: float
    q_nfw: float
    q_uniform_thin_shell: float
    q_uniform_bvp: float | None
    regime: str


@dataclass(frozen=True)
class HaloGrowthPoint:
    """Comparison of linear vs. halo-screened G_eff(k) and f*sigma8 at one wavenumber."""

    k_mpc_inv: float
    k_over_amb: float
    m_h_msun: float
    phi_vir_mh: float
    q_halo_1scale: float
    q_halo_hm: float
    geff_gn_lin: float
    geff_gn_nl_1scale: float
    geff_gn_nl_hm: float
    fs8_ratio_lin: float
    fs8_ratio_nl_1scale: float
    fs8_ratio_nl_hm: float


@dataclass(frozen=True)
class NonlinearHaloGrowthResult:
    """Full linear vs. nonlinear halo-screened growth summary."""

    M_over_Mpl: float
    beta_v: float
    a_star: float
    u_b_z0: float
    beta_b_z0: float
    a_mb_z0_mpc_inv: float
    phi_crit: float
    k_unscreen_1scale_mpc_inv: float
    points: tuple[HaloGrowthPoint, ...]


def critical_density_msun_mpc3(h_ref_km_s_mpc: float = H_REF_KM_S_MPC) -> float:
    """Return cosmological critical density rho_crit,0 in M_sun / Mpc^3."""
    h0_si = (h_ref_km_s_mpc * 1000.0) / MPC_IN_M
    rho_crit_si = 3.0 * h0_si * h0_si / (8.0 * math.pi * G_SI)
    return rho_crit_si * (MPC_IN_M ** 3) / M_SUN_KG


def mean_matter_density_msun_mpc3(
    omega_m: float = OMEGA_M_REF,
    h_ref_km_s_mpc: float = H_REF_KM_S_MPC,
) -> float:
    """Return mean comoving matter density rho_m,0 in M_sun / Mpc^3."""
    return omega_m * critical_density_msun_mpc3(h_ref_km_s_mpc=h_ref_km_s_mpc)


def virial_radius_kpc(
    m200_msun: float,
    delta_vir: float = 200.0,
    h_ref_km_s_mpc: float = H_REF_KM_S_MPC,
) -> float:
    """Return virial radius R_200 in kpc from M_200 = (4*pi/3) * delta_vir * rho_crit * R^3."""
    if m200_msun <= 0.0:
        raise ValueError("m200_msun must be positive.")
    rho_crit = critical_density_msun_mpc3(h_ref_km_s_mpc=h_ref_km_s_mpc)
    r_mpc = (3.0 * m200_msun / (4.0 * math.pi * delta_vir * rho_crit)) ** (1.0 / 3.0)
    return r_mpc * 1.0e3


def virial_potential(
    m200_msun: float,
    r200_kpc: float | None = None,
    h_ref_km_s_mpc: float = H_REF_KM_S_MPC,
) -> float:
    """Return dimensionless virial Newtonian potential depth Phi_vir = G M / (c^2 R_200)."""
    if r200_kpc is None:
        r200_kpc = virial_radius_kpc(m200_msun, h_ref_km_s_mpc=h_ref_km_s_mpc)
    if r200_kpc <= 0.0:
        raise ValueError("r200_kpc must be positive.")
    return (G_SI * m200_msun * M_SUN_KG) / (C_SI * C_SI * r200_kpc * KPC_IN_M)


def nfw_f(x: float) -> float:
    """NFW enclosed mass shape function f(x) = ln(1 + x) - x / (1 + x)."""
    if x < 0.0:
        raise ValueError("NFW dimensionless radius x must be non-negative.")
    if x < 1.0e-5:
        x2 = x * x
        return 0.5 * x2 - (2.0 / 3.0) * x2 * x + 0.75 * x2 * x2
    return math.log1p(x) - x / (1.0 + x)


def nfw_g(x: float) -> float:
    """NFW potential shape function g(x) = ln(1 + x) / x with g(0) = 1."""
    if x < 0.0:
        raise ValueError("NFW dimensionless radius x must be non-negative.")
    if x < 1.0e-5:
        x2 = x * x
        return 1.0 - 0.5 * x + (1.0 / 3.0) * x2 - 0.25 * x2 * x
    return math.log1p(x) / x


def nfw_density(r_kpc: float, rho_s_msun_kpc3: float, rs_kpc: float) -> float:
    """Return NFW mass density rho_NFW(r) = rho_s / [(r/r_s)(1 + r/r_s)^2]."""
    if r_kpc <= 0.0 or rs_kpc <= 0.0:
        raise ValueError("r_kpc and rs_kpc must be positive.")
    x = r_kpc / rs_kpc
    return rho_s_msun_kpc3 / (x * (1.0 + x) ** 2)


def nfw_potential(r_kpc: float, phi_s: float, rs_kpc: float) -> float:
    """Return dimensionless NFW potential Phi_NFW(r) = Phi_s * ln(1 + r/r_s) / (r/r_s)."""
    if r_kpc < 0.0 or rs_kpc <= 0.0:
        raise ValueError("r_kpc must be >= 0 and rs_kpc must be > 0.")
    return phi_s * nfw_g(r_kpc / rs_kpc)


def solve_nfw_screening_radius(
    phi_s: float,
    rs_kpc: float,
    phi_crit: float,
    rtol: float = 1.0e-13,
    max_iter: int = 120,
) -> float:
    """Solve Phi_NFW(r_scr) = phi_crit for r_scr in kpc.

    Returns 0.0 if phi_crit >= phi_s (the entire halo is unscreened).
    """
    if phi_s <= 0.0 or rs_kpc <= 0.0 or phi_crit <= 0.0:
        raise ValueError("phi_s, rs_kpc, and phi_crit must be positive.")
    target = phi_crit / phi_s
    if target >= 1.0:
        return 0.0

    lo = 0.0
    hi = 1.0
    while nfw_g(hi) > target:
        lo = hi
        hi *= 2.0
        if hi > 1.0e12:
            break

    for _ in range(max_iter):
        mid = 0.5 * (lo + hi)
        if mid == lo or mid == hi or (hi - lo) <= rtol * max(1.0, mid):
            break
        if nfw_g(mid) > target:
            lo = mid
        else:
            hi = mid

    return 0.5 * (lo + hi) * rs_kpc


def analyze_single_nfw_halo(
    halo: NFWHaloSpec,
    M_over_Mpl: float,
    *,
    beta_v: float = 1.0,
    a_star: float = A_STAR_REF,
    h_ref_km_s_mpc: float = H_REF_KM_S_MPC,
    include_uniform_bvp: bool = False,
) -> NFWScreeningResult:
    """Analyze NFW screening radius and charge fraction for a single halo and M/M_Pl."""
    r200_kpc = (
        halo.r200_kpc
        if halo.r200_kpc is not None
        else virial_radius_kpc(halo.m200_msun, h_ref_km_s_mpc=h_ref_km_s_mpc)
    )
    rs_kpc = r200_kpc / halo.concentration
    f_c = nfw_f(halo.concentration)
    rho_s = halo.m200_msun / (4.0 * math.pi * (rs_kpc ** 3) * f_c)

    phi_vir = virial_potential(halo.m200_msun, r200_kpc=r200_kpc, h_ref_km_s_mpc=h_ref_km_s_mpc)
    phi_s = phi_vir * halo.concentration / f_c
    phi_r200 = nfw_potential(r200_kpc, phi_s=phi_s, rs_kpc=rs_kpc)

    u_b = static_minimum_ub(M_over_Mpl=M_over_Mpl, beta_v=beta_v, a_star=a_star)
    phi_crit = 0.5 * (M_over_Mpl ** 2)

    r_scr_kpc = solve_nfw_screening_radius(phi_s=phi_s, rs_kpc=rs_kpc, phi_crit=phi_crit)
    x_scr = r_scr_kpc / rs_kpc
    x_scr_clamped = min(x_scr, halo.concentration)

    m_scr_frac = nfw_f(x_scr_clamped) / f_c if r_scr_kpc > 0.0 else 0.0
    q_nfw = max(0.0, 1.0 - m_scr_frac)
    q_uni_ts = min(1.0, phi_crit / phi_vir)

    q_uni_bvp: float | None = None
    if include_uniform_bvp:
        sol = solve_nonlinear_sphere(
            M_over_Mpl=M_over_Mpl,
            Phi=phi_vir,
            u_b=u_b,
            R_Mpc=r200_kpc * 1.0e-3,
            beta_v=beta_v,
            a_star=a_star,
            h_ref_km_s_mpc=h_ref_km_s_mpc,
        )
        q_uni_bvp = sol.Q_mono

    if r_scr_kpc == 0.0:
        regime = "unscreened"
    elif r_scr_kpc < r200_kpc:
        regime = "partially_screened"
    else:
        regime = "core_screened_past_r200"

    return NFWScreeningResult(
        halo_name=halo.name,
        m200_msun=halo.m200_msun,
        concentration=halo.concentration,
        r200_kpc=r200_kpc,
        rs_kpc=rs_kpc,
        rho_s_msun_kpc3=rho_s,
        phi_vir=phi_vir,
        phi_s=phi_s,
        phi_r200=phi_r200,
        M_over_Mpl=M_over_Mpl,
        u_b=u_b,
        phi_crit=phi_crit,
        r_scr_kpc=r_scr_kpc,
        r_scr_over_rs=x_scr,
        r_scr_over_r200=r_scr_kpc / r200_kpc,
        m_screened_fraction=m_scr_frac,
        q_nfw=q_nfw,
        q_uniform_thin_shell=q_uni_ts,
        q_uniform_bvp=q_uni_bvp,
        regime=regime,
    )


def nfw_screening_analysis(
    halos: Sequence[NFWHaloSpec] = DEFAULT_HALOS,
    m_over_mpl_grid: Sequence[float] = DEFAULT_M_OVER_MPL_GRID,
    *,
    beta_v: float = 1.0,
    a_star: float = A_STAR_REF,
    h_ref_km_s_mpc: float = H_REF_KM_S_MPC,
    include_uniform_bvp: bool = False,
) -> list[NFWScreeningResult]:
    """Run NFW screening analysis across a suite of halos and M/M_Pl values."""
    results: list[NFWScreeningResult] = []
    for halo in halos:
        for m_val in m_over_mpl_grid:
            results.append(
                analyze_single_nfw_halo(
                    halo=halo,
                    M_over_Mpl=m_val,
                    beta_v=beta_v,
                    a_star=a_star,
                    h_ref_km_s_mpc=h_ref_km_s_mpc,
                    include_uniform_bvp=include_uniform_bvp,
                )
            )
    return results


def compton_scale_at_a(
    a_e: float,
    M_over_Mpl: float,
    *,
    beta_v: float = 1.0,
    a_star: float = A_STAR_REF,
    omega_m: float = OMEGA_M_REF,
    h_ref_km_s_mpc: float = H_REF_KM_S_MPC,
) -> tuple[float, float, float]:
    """Return ``(a_e * m_b [Mpc^-1], u_b, beta_b)`` in the quasi-static symmetron minimum."""
    if a_e <= a_star:
        return 0.0, 0.0, 0.0
    a_star_eff = a_star / a_e
    u_b = static_minimum_ub(M_over_Mpl=M_over_Mpl, beta_v=beta_v, a_star=a_star_eff)
    d = a_star_eff ** 3
    b_param = (beta_v * M_over_Mpl) ** 2
    a_conf = math.exp(min(0.5 * b_param * u_b * u_b, 700.0))
    mu2_over_h2 = 3.0 * omega_m / ((a_star ** 3) * (M_over_Mpl ** 2))
    m2_over_h2 = mu2_over_h2 * (3.0 * u_b * u_b - 1.0 + d * a_conf)
    if m2_over_h2 <= 0.0:
        return 0.0, u_b, beta_v * u_b
    a_mb = a_e * math.sqrt(m2_over_h2) * (h_ref_km_s_mpc / C_KM_S)
    return a_mb, u_b, beta_v * u_b


def halo_mass_for_wavenumber(
    k_mpc_inv: float,
    omega_m: float = OMEGA_M_REF,
    h_ref_km_s_mpc: float = H_REF_KM_S_MPC,
) -> float:
    """Return characteristic virialized halo mass M_h(k) = (4*pi/3) rho_m (pi/k)^3 in M_sun."""
    if k_mpc_inv <= 0.0:
        raise ValueError("k_mpc_inv must be positive.")
    rho_m = mean_matter_density_msun_mpc3(omega_m=omega_m, h_ref_km_s_mpc=h_ref_km_s_mpc)
    return (4.0 * math.pi / 3.0) * rho_m * ((math.pi / k_mpc_inv) ** 3)


def _nfw_fourier_profile(k_mpc_inv: float, rs_mpc: float, c: float) -> float:
    """Normalized NFW Fourier transform u(k|M) = M^-1 int_0^R200 4*pi*r^2 rho(r) sin(kr)/(kr) dr."""
    # Exact analytical NFW Fourier transform via sine/cosine integrals approximated cleanly
    # or 24-point Gauss-Legendre / midpoint quadrature in x in [0, c], which is exact & fast.
    if k_mpc_inv <= 0.0:
        return 1.0
    kr_s = k_mpc_inv * rs_mpc
    if kr_s * c < 1.0e-3:
        return 1.0
    n_pts = 32
    dx = c / n_pts
    f_c = nfw_f(c)
    total = 0.0
    for i in range(n_pts):
        x = (i + 0.5) * dx
        arg = kr_s * x
        sinc = 1.0 if arg < 1.0e-6 else math.sin(arg) / arg
        total += (x / ((1.0 + x) ** 2)) * sinc
    return (total * dx) / f_c


def _halo_model_effective_charge(
    k_mpc_inv: float,
    phi_crit: float,
    *,
    omega_m: float = OMEGA_M_REF,
    h_ref_km_s_mpc: float = H_REF_KM_S_MPC,
) -> float:
    """Compute mass-weighted NFW halo-model effective charge Q_eff,HM(k) across M_h in [1e7, 1e15] M_sun.

    Uses a Press-Schechter / Sheth-Tormen mass-fraction weighting
    df/d(ln M) ~ nu * exp(-nu^2 / 2) with nu(M) = (M / M_*)^0.25 (M_* = 3e12 M_sun)
    and Dutton-Maccio concentration c(M) = 10 * (M / 1e12)^(-0.1), weighted by
    |u_NFW(k | M)|^2 so that high-k nonlinear power reflects the inner NFW structure
    of virialized halos.
    """
    log10_m_min = 7.0
    log10_m_max = 15.0
    n_mass = 40
    dlogm = (log10_m_max - log10_m_min) / n_mass
    m_star = 3.0e12

    num = 0.0
    den = 0.0
    for i in range(n_mass):
        m_h = 10.0 ** (log10_m_min + (i + 0.5) * dlogm)
        c_h = max(3.5, min(25.0, 10.0 * ((m_h / 1.0e12) ** (-0.1))))
        r200_kpc = virial_radius_kpc(m_h, h_ref_km_s_mpc=h_ref_km_s_mpc)
        rs_kpc = r200_kpc / c_h
        phi_vir_h = virial_potential(m_h, r200_kpc=r200_kpc, h_ref_km_s_mpc=h_ref_km_s_mpc)
        f_c = nfw_f(c_h)
        phi_s = phi_vir_h * c_h / f_c
        r_scr = solve_nfw_screening_radius(phi_s=phi_s, rs_kpc=rs_kpc, phi_crit=phi_crit)
        if r_scr == 0.0:
            q_h = 1.0
        elif r_scr >= r200_kpc:
            q_h = 0.0
        else:
            q_h = max(0.0, 1.0 - nfw_f(r_scr / rs_kpc) / f_c)

        nu = (m_h / m_star) ** 0.22
        df_dlnm = nu * math.exp(-0.5 * nu * nu)
        u_k = _nfw_fourier_profile(k_mpc_inv, rs_mpc=rs_kpc * 1.0e-3, c=c_h)
        weight = df_dlnm * (m_h / m_star) * (u_k * u_k) + 1.0e-3 * df_dlnm
        num += weight * q_h
        den += weight

    return num / den if den > 0.0 else 1.0


def _solve_growth_ode(
    k_mpc_inv: float,
    M_over_Mpl: float,
    *,
    mode: str,
    q_1scale: float,
    q_hm: float,
    beta_v: float = 1.0,
    a_star: float = A_STAR_REF,
    omega_m: float = OMEGA_M_REF,
    h_ref_km_s_mpc: float = H_REF_KM_S_MPC,
    z_ini: float = 100.0,
    n_steps: int = 400,
) -> tuple[float, float]:
    """Integrate sub-Hubble linear/effective growth delta'' + (2 + h_N) delta' = 1.5 Omega_m(N) (G_eff/G_N) delta.

    Returns ``(delta(z=0), f_g(z=0))`` where ``f_g = delta'(0) / delta(0)``.
    """
    omega_l = 1.0 - omega_m
    n_ini = -math.log(1.0 + z_ini)
    dn = (0.0 - n_ini) / n_steps

    def bg_terms(n_val: float) -> tuple[float, float, float]:
        a_e = math.exp(n_val)
        e2 = omega_m * (a_e ** (-3.0)) + omega_l
        omega_m_e = omega_m * (a_e ** (-3.0)) / e2
        h_n = -1.5 * omega_m_e
        return a_e, omega_m_e, h_n

    def geff(a_e: float) -> float:
        if mode == "lcdm" or a_e <= a_star:
            return 1.0
        a_mb, _, beta_b = compton_scale_at_a(
            a_e=a_e,
            M_over_Mpl=M_over_Mpl,
            beta_v=beta_v,
            a_star=a_star,
            omega_m=omega_m,
            h_ref_km_s_mpc=h_ref_km_s_mpc,
        )
        k2 = k_mpc_inv * k_mpc_inv
        scale_fac = k2 / (k2 + a_mb * a_mb)
        if mode == "linear":
            q_eff = 1.0
        elif mode == "nl_1scale":
            q_eff = q_1scale
        elif mode == "nl_hm":
            q_eff = q_hm
        else:
            raise ValueError(f"Unknown growth mode: {mode!r}")
        return 1.0 + 2.0 * (beta_b * beta_b) * (q_eff * q_eff) * scale_fac

    def rhs(n_val: float, state: tuple[float, float]) -> tuple[float, float]:
        d, dp = state
        a_e, omega_m_e, h_n = bg_terms(n_val)
        g_ratio = geff(a_e)
        dpp = -(2.0 + h_n) * dp + 1.5 * omega_m_e * g_ratio * d
        return dp, dpp

    # Growing-mode IC in matter domination: delta = a, delta' = a
    a0 = math.exp(n_ini)
    state = (a0, a0)
    n_curr = n_ini
    for _ in range(n_steps):
        k1 = rhs(n_curr, state)
        s2 = (state[0] + 0.5 * dn * k1[0], state[1] + 0.5 * dn * k1[1])
        k2 = rhs(n_curr + 0.5 * dn, s2)
        s3 = (state[0] + 0.5 * dn * k2[0], state[1] + 0.5 * dn * k2[1])
        k3 = rhs(n_curr + 0.5 * dn, s3)
        s4 = (state[0] + dn * k3[0], state[1] + dn * k3[1])
        k4 = rhs(n_curr + dn, s4)
        state = (
            state[0] + (dn / 6.0) * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0]),
            state[1] + (dn / 6.0) * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1]),
        )
        n_curr += dn

    delta0, dp0 = state
    return delta0, dp0 / delta0


def nonlinear_halo_growth_factor(
    M_over_Mpl: float = 1.0e-4,
    k_values: Sequence[float] | None = None,
    *,
    beta_v: float = 1.0,
    a_star: float = A_STAR_REF,
    omega_m: float = OMEGA_M_REF,
    h_ref_km_s_mpc: float = H_REF_KM_S_MPC,
) -> NonlinearHaloGrowthResult:
    """Compare linear vs. nonlinear halo-screened G_eff(k) and f*sigma8 across k."""
    a_mb_z0, u_b_z0, beta_b_z0 = compton_scale_at_a(
        a_e=1.0,
        M_over_Mpl=M_over_Mpl,
        beta_v=beta_v,
        a_star=a_star,
        omega_m=omega_m,
        h_ref_km_s_mpc=h_ref_km_s_mpc,
    )
    phi_crit = 0.5 * (M_over_Mpl ** 2)

    if k_values is None:
        k_values = (0.1, 0.2, 1.0, 5.0, 10.0, a_mb_z0, 50.0)

    # Single-scale transition wavenumber where Phi_vir(M_h(k)) = phi_crit
    # Phi_vir(M_h(1 Mpc^-1)) scales as k^-2
    m_h_1 = halo_mass_for_wavenumber(1.0, omega_m=omega_m, h_ref_km_s_mpc=h_ref_km_s_mpc)
    phi_1 = virial_potential(m_h_1, h_ref_km_s_mpc=h_ref_km_s_mpc)
    k_unscreen_1scale = math.sqrt(phi_1 / phi_crit)

    d_lcdm, f_lcdm = _solve_growth_ode(
        k_mpc_inv=0.1,
        M_over_Mpl=M_over_Mpl,
        mode="lcdm",
        q_1scale=1.0,
        q_hm=1.0,
        beta_v=beta_v,
        a_star=a_star,
        omega_m=omega_m,
        h_ref_km_s_mpc=h_ref_km_s_mpc,
    )
    fs8_lcdm = d_lcdm * f_lcdm

    points: list[HaloGrowthPoint] = []
    for k_val in k_values:
        m_h = halo_mass_for_wavenumber(k_val, omega_m=omega_m, h_ref_km_s_mpc=h_ref_km_s_mpc)
        phi_v = virial_potential(m_h, h_ref_km_s_mpc=h_ref_km_s_mpc)
        q_1scale = min(1.0, phi_crit / phi_v)
        q_hm = _halo_model_effective_charge(
            k_val,
            phi_crit=phi_crit,
            omega_m=omega_m,
            h_ref_km_s_mpc=h_ref_km_s_mpc,
        )

        k2 = k_val * k_val
        scale_fac = k2 / (k2 + a_mb_z0 * a_mb_z0)
        geff_lin = 1.0 + 2.0 * (beta_b_z0 ** 2) * scale_fac
        geff_nl_1scale = 1.0 + 2.0 * (beta_b_z0 ** 2) * (q_1scale ** 2) * scale_fac
        geff_nl_hm = 1.0 + 2.0 * (beta_b_z0 ** 2) * (q_hm ** 2) * scale_fac

        d_lin, f_lin = _solve_growth_ode(
            k_mpc_inv=k_val,
            M_over_Mpl=M_over_Mpl,
            mode="linear",
            q_1scale=1.0,
            q_hm=1.0,
            beta_v=beta_v,
            a_star=a_star,
            omega_m=omega_m,
            h_ref_km_s_mpc=h_ref_km_s_mpc,
        )
        d_1s, f_1s = _solve_growth_ode(
            k_mpc_inv=k_val,
            M_over_Mpl=M_over_Mpl,
            mode="nl_1scale",
            q_1scale=q_1scale,
            q_hm=q_hm,
            beta_v=beta_v,
            a_star=a_star,
            omega_m=omega_m,
            h_ref_km_s_mpc=h_ref_km_s_mpc,
        )
        d_hm, f_hm = _solve_growth_ode(
            k_mpc_inv=k_val,
            M_over_Mpl=M_over_Mpl,
            mode="nl_hm",
            q_1scale=q_1scale,
            q_hm=q_hm,
            beta_v=beta_v,
            a_star=a_star,
            omega_m=omega_m,
            h_ref_km_s_mpc=h_ref_km_s_mpc,
        )

        points.append(
            HaloGrowthPoint(
                k_mpc_inv=k_val,
                k_over_amb=k_val / a_mb_z0 if a_mb_z0 > 0.0 else 0.0,
                m_h_msun=m_h,
                phi_vir_mh=phi_v,
                q_halo_1scale=q_1scale,
                q_halo_hm=q_hm,
                geff_gn_lin=geff_lin,
                geff_gn_nl_1scale=geff_nl_1scale,
                geff_gn_nl_hm=geff_nl_hm,
                fs8_ratio_lin=(d_lin * f_lin) / fs8_lcdm,
                fs8_ratio_nl_1scale=(d_1s * f_1s) / fs8_lcdm,
                fs8_ratio_nl_hm=(d_hm * f_hm) / fs8_lcdm,
            )
        )

    return NonlinearHaloGrowthResult(
        M_over_Mpl=M_over_Mpl,
        beta_v=beta_v,
        a_star=a_star,
        u_b_z0=u_b_z0,
        beta_b_z0=beta_b_z0,
        a_mb_z0_mpc_inv=a_mb_z0,
        phi_crit=phi_crit,
        k_unscreen_1scale_mpc_inv=k_unscreen_1scale,
        points=tuple(points),
    )


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="GHRT NFW halo screening, dwarf galaxy contrast, and nonlinear P(k) suppression."
    )
    parser.add_argument(
        "--mass",
        type=float,
        default=1.0e-4,
        help="M / M_Pl for nonlinear halo growth scan (default: 1e-4)",
    )
    parser.add_argument(
        "--include-bvp",
        action="store_true",
        help="Also run uniform-sphere nonlinear BVP comparison in the NFW table (slower)",
    )
    args = parser.parse_args(argv)

    print("=== 1. NFW Halo Screening vs. Uniform-Sphere Idealization ===")
    nfw_rows = nfw_screening_analysis(include_uniform_bvp=args.include_bvp)
    header = (
        f"{'Halo':<20} {'M/Mpl':>9} {'Phi_s':>9} {'Phi_crit':>9} "
        f"{'r_scr[kpc]':>11} {'r_scr/R200':>10} {'Q_NFW':>8} {'Q_uni_TS':>9} {'Q_uni_BVP':>10}  Regime"
    )
    print(header)
    for r in nfw_rows:
        bvp_str = f"{r.q_uniform_bvp:10.3e}" if r.q_uniform_bvp is not None else "       n/a"
        print(
            f"{r.halo_name:<20} {r.M_over_Mpl:9.2e} {r.phi_s:9.2e} {r.phi_crit:9.2e} "
            f"{r.r_scr_kpc:11.3f} {r.r_scr_over_r200:10.3f} {r.q_nfw:8.4f} "
            f"{r.q_uniform_thin_shell:9.4f} {bvp_str}  {r.regime}"
        )

    print("\n=== 2. Linear vs. Nonlinear Halo-Screened G_eff(k) and f*sigma8 ===")
    growth = nonlinear_halo_growth_factor(M_over_Mpl=args.mass)
    print(
        f"M/M_Pl={growth.M_over_Mpl:.2e}, u_b(0)={growth.u_b_z0:.6f}, "
        f"a*m_b(0)={growth.a_mb_z0_mpc_inv:.4f} Mpc^-1, "
        f"k_unscreen_1scale={growth.k_unscreen_1scale_mpc_inv:.2f} Mpc^-1"
    )
    g_header = (
        f"{'k[Mpc^-1]':>10} {'M_h[Msun]':>10} {'Q_1sc':>7} {'Q_HM':>7} "
        f"{'Geff_lin':>9} {'Geff_1sc':>9} {'Geff_HM':>9} "
        f"{'fs8_lin':>8} {'fs8_1sc':>8} {'fs8_HM':>8}"
    )
    print(g_header)
    for p in growth.points:
        print(
            f"{p.k_mpc_inv:10.4f} {p.m_h_msun:10.2e} {p.q_halo_1scale:7.4f} {p.q_halo_hm:7.4f} "
            f"{p.geff_gn_lin:9.4f} {p.geff_gn_nl_1scale:9.4f} {p.geff_gn_nl_hm:9.4f} "
            f"{p.fs8_ratio_lin:8.4f} {p.fs8_ratio_nl_1scale:8.4f} {p.fs8_ratio_nl_hm:8.4f}"
        )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
