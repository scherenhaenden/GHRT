#!/usr/bin/env python3
"""Coupled dynamical reheating, BBN T_RH, and baryogenesis/EDM benchmarks.

Pure Python standard library implementation matching the conventions of:
- docs/topic-13-reheating-and-thermal-history.md
- docs/topic-15-cp-baryogenesis-edm.md

This module provides:
1. ``solve_coupled_reheating``: RK4 integration of the coupled FRW reheating
   system in e-folds N = ln(a / a_init) with an integrated energy
   balance diagnostic, distinguishing T_max, T_RH (Gamma_phi = 3 H),
   and T_budget.
2. ``evaluate_bbn_energy_deficit``: reproduces the GHRT-VPT present dark-energy
   deficit relative to rho_R(5.96 MeV) (1.771318e38 and 6.24e40).
3. ``evaluate_cp_baryogenesis_and_edm``: evaluates Benchmark A (derivative
   sphaleron bias + Boltzmann washout ODE) and Benchmark B (dimension-6
   CP-odd top Yukawa C_tH / Lambda^2 wall phase gradient and two-loop
   Barr-Zee electron EDM) against eta_B = 6.13e-10 and |d_e| < 4.1e-30 e cm.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
import math


# Physical constants in natural units (GeV, unless noted)
HBAR_C_GEV_CM = 1.973_269_804e-14  # GeV * cm
MPL_REDUCED_GEV = 2.435e18  # Reduced Planck mass M_Pl = (8 pi G)^(-1/2) [GeV]
ALPHA_EM = 1.0 / 137.035_999_084
M_ELECTRON_GEV = 0.510_998_950e-3
M_TOP_GEV = 172.76
M_HIGGS_GEV = 125.25
V_EW_GEV = 246.22
Y_TOP_SM = math.sqrt(2.0) * M_TOP_GEV / V_EW_GEV

# Topic 13 & Topic 15 reference benchmarks
E_STAR_MEV = 2.240_365_323e-9  # 2.240365323 meV in MeV
E_STAR_GEV = E_STAR_MEV * 1.0e-3
DELTA_U_OVER_U_LAMBDA = 0.002_840_086
T_RH_BBN_MIN_MEV = 5.96
T_RH_BBN_MIN_GEV = T_RH_BBN_MIN_MEV * 1.0e-3
G_STAR_MEV = 10.75
G_STAR_EW = 106.75

ETA_B_OBS = 6.13e-10
S_OVER_N_GAMMA = 7.04
Y_B_OBS = ETA_B_OBS / S_OVER_N_GAMMA
DE_LIMIT_E_CM = 4.1e-30  # HfF+ 90% CL (Roussy et al. 2023 / PDG 2025)


@dataclass(frozen=True)
class ReheatingResult:
    """Result of integrating the coupled dynamical reheating ODE system."""

    v_parent_quarter_gev: float
    gamma_phi_gev: float
    w_phi: float
    g_star: float
    xi_budget: float
    h_init_gev: float
    gamma_over_h_init: float
    t_budget_gev: float
    t_max_gev: float
    t_rh_3h_gev: float
    t_rh_h_gev: float
    t_eq_dynamical_gev: float
    n_folds_integrated: float
    n_eq_crossover: float
    tau_end: float
    final_y_phi: float
    final_y_r: float
    conservation_residual_max: float
    passes_bbn_t_rh: bool
    is_perturbative: bool


@dataclass(frozen=True)
class BBNDeficitResult:
    """Comparison of present dark-energy density and VPT Delta_U to BBN."""

    e_star_mev: float
    t_bbn_mev: float
    g_star: float
    delta_u_over_u_lambda: float
    rho_r_bbn_over_u_lambda: float
    rho_r_bbn_over_delta_u: float
    t_budget_u_lambda_mev: float
    t_budget_delta_u_mev: float


@dataclass(frozen=True)
class BaryogenesisEDMResult:
    """Evaluation of Benchmark A and Benchmark B baryogenesis and EDM bounds."""

    # Benchmark A: derivative sphaleron bias
    lambda_bl_gev: float
    phi_dot_gev2: float
    t_rh_a_gev: float
    kappa_sph: float
    mu_bl_gev: float
    y_b_a_est: float
    y_b_a_ode: float
    eta_b_a_ode: float
    reaches_eta_b_a: bool

    # Benchmark B: CP-odd top Yukawa C_tH / Lambda^2
    im_c_th: float
    lambda_np_gev: float
    wall_width_gev_inv: float
    kappa_ewbg: float
    d_arg_mt_dz_max_gev: float
    delta_theta_t: float
    tilde_kappa_t: float
    eta_b_b: float
    d_e_barrzee_e_cm: float
    reaches_eta_b_b: bool
    passes_edm_bound_b: bool
    jointly_viable_b: bool


def radiation_temperature_gev(rho_r_gev4: float, g_star: float) -> float:
    """Convert radiation energy density [GeV^4] to temperature [GeV]."""
    if not (0 <= rho_r_gev4 < math.inf and 0 < g_star < math.inf):
        raise ValueError("Require finite nonnegative radiation and positive g_star")
    return (30.0 * rho_r_gev4 / (math.pi**2 * g_star)) ** 0.25


def evaluate_bbn_energy_deficit(
    e_star_mev: float = E_STAR_MEV,
    t_bbn_mev: float = T_RH_BBN_MIN_MEV,
    g_star: float = G_STAR_MEV,
    delta_u_over_u_lambda: float = DELTA_U_OVER_U_LAMBDA,
) -> BBNDeficitResult:
    """Quantify the present dark-energy and VPT Delta_U deficit vs. 5.96 MeV."""
    if not all(0 < v < math.inf for v in (e_star_mev, t_bbn_mev, g_star, delta_u_over_u_lambda)):
        raise ValueError("Require finite positive scales, g_star and released fraction")
    ratio_u_lambda = (math.pi**2 / 30.0) * g_star * (t_bbn_mev / e_star_mev) ** 4
    ratio_delta_u = ratio_u_lambda / delta_u_over_u_lambda
    t_budget_u = (30.0 / (math.pi**2 * g_star)) ** 0.25 * e_star_mev
    t_budget_du = t_budget_u * (delta_u_over_u_lambda**0.25)
    return BBNDeficitResult(
        e_star_mev=e_star_mev,
        t_bbn_mev=t_bbn_mev,
        g_star=g_star,
        delta_u_over_u_lambda=delta_u_over_u_lambda,
        rho_r_bbn_over_u_lambda=ratio_u_lambda,
        rho_r_bbn_over_delta_u=ratio_delta_u,
        t_budget_u_lambda_mev=t_budget_u,
        t_budget_delta_u_mev=t_budget_du,
    )


def solve_coupled_reheating(
    v_parent_quarter_gev: float = 1.0e9,
    gamma_phi_gev: float = 1.0e-20,
    w_phi: float = 0.0,
    g_star: float = G_STAR_MEV,
    xi_budget: float = 1.0,
    initial_rad_fraction: float = 0.0,
    max_e_folds: float = 60.0,
    max_steps: int = 20000,
    step_limit: float = 0.01,
) -> ReheatingResult:
    """Integrate coupled reheating ODEs in N = ln(a / a_init) using RK4.

    Equations in dimensionless variables y_phi = rho_phi / rho_init,
    y_R = rho_R / rho_init, h = H / H_init = sqrt(y_phi + y_R),
    gamma = Gamma_phi / H_init:
        dy_phi/dN = -3*(1 + w_phi)*y_phi - (gamma / h)*y_phi
        dy_R/dN   = -4*y_R + (gamma / h)*y_phi
        dW/dN     =  3*(1 + w_phi)*y_phi + 4*y_R
        dtau/dN   =  1 / h

    Covariant conservation nabla_mu T_total^{mu 0} = 0 requires:
        y_phi(N) + y_R(N) + W(N) = y_phi(0) + y_R(0) = 1.
    """
    if not (0 < step_limit <= 0.05 and 0 < max_e_folds < math.inf and max_steps > 0):
        raise ValueError("Require positive integration limits and step_limit <= 0.05")
    if not (-1 <= w_phi <= 1 and 0 < xi_budget <= 1 and 0 < g_star < math.inf):
        raise ValueError("Require -1 <= w_phi <= 1, 0 < xi_budget <= 1 and positive g_star")
    if not (0 < v_parent_quarter_gev < math.inf and 0 < gamma_phi_gev < math.inf):
        raise ValueError("v_parent_quarter_gev and gamma_phi_gev must be positive.")
    if not (0.0 <= initial_rad_fraction < 1.0):
        raise ValueError("initial_rad_fraction must lie in [0, 1).")

    rho_init = v_parent_quarter_gev**4
    h_init = math.sqrt(rho_init / (3.0 * MPL_REDUCED_GEV**2))
    gamma = gamma_phi_gev / h_init

    # xi_budget labels a comparison budget only. All energy lost by phi enters radiation.
    t_budget = radiation_temperature_gev(xi_budget * rho_init, g_star)
    # Topic 13 convention: Gamma_phi = 3 H(T_RH)
    t_rh_3h = (10.0 * MPL_REDUCED_GEV**2 * gamma_phi_gev**2 / (math.pi**2 * g_star)) ** 0.25
    # Alternative convention: Gamma_phi = H(T_RH)
    t_rh_h = (90.0 * MPL_REDUCED_GEV**2 * gamma_phi_gev**2 / (math.pi**2 * g_star)) ** 0.25

    def derivs(state: tuple[float, float, float, float]) -> tuple[float, float, float, float]:
        yp, yr, _w_work, _tau = state
        yp_pos = max(yp, 0.0)
        yr_pos = max(yr, 0.0)
        h = math.sqrt(max(yp_pos + yr_pos, 1.0e-300))
        transfer = (gamma / h) * yp_pos
        dyp = -3.0 * (1.0 + w_phi) * yp_pos - transfer
        dyr = -4.0 * yr_pos + transfer
        dw = 3.0 * (1.0 + w_phi) * yp_pos + 4.0 * yr_pos
        dtau = 1.0 / h
        return dyp, dyr, dw, dtau

    def rk4_step(
        state: tuple[float, float, float, float], dn: float
    ) -> tuple[float, float, float, float]:
        k1 = derivs(state)
        s2 = tuple(state[i] + 0.5 * dn * k1[i] for i in range(4))
        k2 = derivs(s2)  # type: ignore[arg-type]
        s3 = tuple(state[i] + 0.5 * dn * k2[i] for i in range(4))
        k3 = derivs(s3)  # type: ignore[arg-type]
        s4 = tuple(state[i] + dn * k3[i] for i in range(4))
        k4 = derivs(s4)  # type: ignore[arg-type]
        return tuple(
            state[i] + (dn / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i])
            for i in range(4)
        )  # type: ignore[return-value]

    state: tuple[float, float, float, float] = (
        1.0 - initial_rad_fraction,
        initial_rad_fraction,
        0.0,
        0.0,
    )
    n_cur = 0.0
    max_yr = state[1]
    max_cons_res = 0.0
    n_eq = 0.0 if initial_rad_fraction == 0.5 else math.nan
    t_eq_dyn = radiation_temperature_gev(state[1] * rho_init, g_star) if n_eq == 0 else math.nan
    prev_diff = state[1] - state[0]

    for _ in range(max_steps):
        yp, yr, w_work, _tau = state
        h = math.sqrt(max(yp + yr, 1.0e-300))
        # Adaptive step keeps gamma*dn/h small during stiff decay transition
        rate_ratio = gamma / h
        dn = min(step_limit, 0.05 / max(1.0, rate_ratio))
        if n_cur + dn > max_e_folds:
            dn = max_e_folds - n_cur
        if dn <= 0.0:
            break

        previous = state
        next_state = rk4_step(previous, dn)
        # Clamp tiny negative underflow after complete phi decay
        if next_state[0] < 0.0:
            next_state = (0.0, next_state[1], next_state[2], next_state[3])

        n_cur += dn
        state = next_state
        yp, yr, w_work, _tau = state

        if yr > max_yr:
            max_yr = yr

        cons_res = abs((yp + yr + w_work) - 1.0)
        if cons_res > max_cons_res:
            max_cons_res = cons_res

        diff = yr - yp
        if math.isnan(n_eq) and prev_diff < 0.0 and diff >= 0.0:
            # Resolve equality inside the step rather than using the next mesh point.
            lo, hi = 0.0, dn
            for _ in range(35):
                mid = (lo + hi) / 2
                at_eq = rk4_step(previous, mid)
                if at_eq[1] >= at_eq[0]:
                    hi = mid
                else:
                    lo = mid
            n_eq = n_cur - dn + mid
            t_eq_dyn = radiation_temperature_gev(at_eq[1] * rho_init, g_star)
        prev_diff = diff

        # Stop once phi has decayed to negligible fraction and crossover occurred
        if yp <= 1.0e-18 * max(yr, 1.0e-300):
            break
        if n_cur >= max_e_folds:
            break

    else:
        raise RuntimeError("Reheating integration exhausted max_steps")
    t_max = radiation_temperature_gev(max_yr * rho_init, g_star)
    return ReheatingResult(
        v_parent_quarter_gev=v_parent_quarter_gev,
        gamma_phi_gev=gamma_phi_gev,
        w_phi=w_phi,
        g_star=g_star,
        xi_budget=xi_budget,
        h_init_gev=h_init,
        gamma_over_h_init=gamma,
        t_budget_gev=t_budget,
        t_max_gev=t_max,
        t_rh_3h_gev=t_rh_3h,
        t_rh_h_gev=t_rh_h,
        t_eq_dynamical_gev=t_eq_dyn,
        n_folds_integrated=n_cur,
        n_eq_crossover=n_eq,
        tau_end=state[3],
        final_y_phi=state[0],
        final_y_r=state[1],
        conservation_residual_max=max_cons_res,
        passes_bbn_t_rh=(gamma < 1 and math.isfinite(n_eq)
                         and t_max >= t_rh_3h > T_RH_BBN_MIN_GEV),
        is_perturbative=(gamma < 1.0),
    )


def _barrzee_loop_g(z: float, n_grid: int = 400) -> float:
    """Compute Barr-Zee loop integral g(z) = (z/2) * int_0^1 dx ln(x(1-x)/z) / (x(1-x) - z)."""
    if z <= 0.0:
        raise ValueError("z must be positive.")
    # x = t^4/2 softens the endpoint logarithm. Symmetry supplies the other half.
    if n_grid <= 0 or n_grid % 2:
        raise ValueError("Simpson quadrature requires a positive even grid")
    terms = []
    for i in range(1, n_grid + 1):
        t = i / n_grid
        x = 0.5 * t**4
        ratio = x * (1 - x) / z
        integrand = math.log(ratio) / (ratio - 1) if ratio != 1 else 1.0
        weight = 1 if i == n_grid else (4 if i % 2 else 2)
        terms.append(weight * 2 * t**3 * integrand)
    return math.fsum(terms) / (3 * n_grid)


def evaluate_cp_baryogenesis_and_edm(
    # Benchmark A parameters
    lambda_bl_gev: float = 2.3e12,
    phi_dot_gev2: float = 1.0e8,
    t_rh_a_gev: float = 200.0,
    kappa_sph: float = 0.02,
    gamma_wash_over_h: float = 0.1,
    # Benchmark B parameters
    im_c_th: float = 1.0,
    lambda_np_gev: float = 1000.0,
    wall_width_gev_inv: float = 0.05,
    kappa_ewbg: float = 0.02,
) -> BaryogenesisEDMResult:
    """Evaluate Benchmark A (sphaleron bias) and Benchmark B (C_tH + Barr-Zee EDM)."""
    if not all(0 < scale < math.inf for scale in
               (lambda_bl_gev, t_rh_a_gev, lambda_np_gev, wall_width_gev_inv)):
        raise ValueError("Require positive finite scales, temperature and wall width")
    if not 0 <= gamma_wash_over_h < math.inf:
        raise ValueError("Require a finite, nonnegative washout rate")
    # --- Benchmark A ---
    mu_bl = phi_dot_gev2 / lambda_bl_gev
    s_entropy = (2.0 * math.pi**2 / 45.0) * G_STAR_EW * t_rh_a_gev**3
    y_b_a_est = kappa_sph * mu_bl * (t_rh_a_gev**2) / s_entropy

    # Exact constant source and washout over one unit of u = H t.
    wash = -math.expm1(-gamma_wash_over_h) / gamma_wash_over_h if gamma_wash_over_h else 1.0
    y_b_ode = y_b_a_est * wash
    eta_b_a = S_OVER_N_GAMMA * y_b_ode
    reaches_a = (0.5 * ETA_B_OBS <= eta_b_a <= 2.0 * ETA_B_OBS)

    # --- Benchmark B ---
    # h=v(1+tanh(z/L))/2. |h h'| is maximal at tanh(z/L)=1/3.
    d_arg_mt_dz_max = (abs(im_c_th) / (Y_TOP_SM * lambda_np_gev**2)
                       * 8 * V_EW_GEV**2 / (27 * wall_width_gev_inv))
    delta_theta_t = (im_c_th * V_EW_GEV**2) / (2.0 * Y_TOP_SM * lambda_np_gev**2)
    tilde_kappa_t = (im_c_th * V_EW_GEV**2) / (Y_TOP_SM * lambda_np_gev**2)

    # Assumed transport ansatz: eta_B ~ kappa_ewbg * delta_theta_t * 1e-6
    # (for kappa_ewbg ~ 0.02 and delta_theta_t ~ 0.03, eta_B ~ 6e-10)
    eta_b_b = kappa_ewbg * delta_theta_t * 1.0e-6

    # Photon-Higgs term, Brod et al. arXiv:1310.1385 (2.2)-(2.4), f1=2g.
    z_th = (M_TOP_GEV / M_HIGGS_GEV) ** 2
    g_bz = _barrzee_loop_g(z_th)
    q_t = 2.0 / 3.0
    n_c = 3.0
    d_e_gev_inv = (
        (ALPHA_EM * (q_t**2) * n_c / (8.0 * math.pi**3))
        * (M_ELECTRON_GEV / (V_EW_GEV**2))
        * abs(tilde_kappa_t)
        * g_bz
    )
    d_e_cm = d_e_gev_inv * HBAR_C_GEV_CM

    reaches_b = (0.5 * ETA_B_OBS <= eta_b_b <= 2.0 * ETA_B_OBS)
    passes_edm = d_e_cm < DE_LIMIT_E_CM
    jointly_viable = reaches_b and passes_edm

    return BaryogenesisEDMResult(
        lambda_bl_gev=lambda_bl_gev,
        phi_dot_gev2=phi_dot_gev2,
        t_rh_a_gev=t_rh_a_gev,
        kappa_sph=kappa_sph,
        mu_bl_gev=mu_bl,
        y_b_a_est=y_b_a_est,
        y_b_a_ode=y_b_ode,
        eta_b_a_ode=eta_b_a,
        reaches_eta_b_a=reaches_a,
        im_c_th=im_c_th,
        lambda_np_gev=lambda_np_gev,
        wall_width_gev_inv=wall_width_gev_inv,
        kappa_ewbg=kappa_ewbg,
        d_arg_mt_dz_max_gev=d_arg_mt_dz_max,
        delta_theta_t=delta_theta_t,
        tilde_kappa_t=tilde_kappa_t,
        eta_b_b=eta_b_b,
        d_e_barrzee_e_cm=d_e_cm,
        reaches_eta_b_b=reaches_b,
        passes_edm_bound_b=passes_edm,
        jointly_viable_b=jointly_viable,
    )


def main() -> int:
    """CLI entry point for coupled reheating and baryogenesis/EDM benchmarks."""
    parser = argparse.ArgumentParser(
        description="GHRT coupled dynamical reheating, BBN T_RH, and baryogenesis/EDM benchmarks."
    )
    parser.add_argument(
        "--v-parent",
        type=float,
        default=1.0e9,
        help="Parent pocket scale V_parent^(1/4) in GeV (default: 1e9).",
    )
    parser.add_argument(
        "--gamma-phi",
        type=float,
        default=1.0e-20,
        help="Decay width Gamma_phi in GeV (default: 1e-20).",
    )
    parser.add_argument(
        "--im-cth",
        type=float,
        default=1.0,
        help="Dimension-6 CP-odd top Yukawa Im(C_tH) (default: 1.0).",
    )
    parser.add_argument(
        "--lambda-np",
        type=float,
        default=1000.0,
        help="New physics scale Lambda in GeV for Benchmark B (default: 1000).",
    )
    args = parser.parse_args()

    deficit = evaluate_bbn_energy_deficit()
    reh = solve_coupled_reheating(
        v_parent_quarter_gev=args.v_parent,
        gamma_phi_gev=args.gamma_phi,
    )
    cp_res = evaluate_cp_baryogenesis_and_edm(
        im_c_th=args.im_cth,
        lambda_np_gev=args.lambda_np,
    )

    print("=== 1. Present Dark-Energy & VPT Deficit vs. BBN (5.96 MeV) ===")
    print(f"rho_R(5.96 MeV) / u_Lambda = {deficit.rho_r_bbn_over_u_lambda:.6e}")
    print(f"rho_R(5.96 MeV) / Delta_U  = {deficit.rho_r_bbn_over_delta_u:.6e}")
    print(f"T_budget(u_Lambda)         = {deficit.t_budget_u_lambda_mev:.6e} MeV")
    print()
    print("=== 2. Coupled Dynamical Reheating (High-Energy Pocket) ===")
    print(f"V_parent^(1/4)             = {reh.v_parent_quarter_gev:.3e} GeV")
    print(f"Gamma_phi                  = {reh.gamma_phi_gev:.3e} GeV (Gamma/H_init={reh.gamma_over_h_init:.3e})")
    print(f"T_budget (xi=1)            = {reh.t_budget_gev:.6e} GeV")
    print(f"T_max (dynamical)          = {reh.t_max_gev:.6e} GeV")
    print(f"T_RH (Gamma=3H)            = {reh.t_rh_3h_gev * 1e3:.4f} MeV (passes >5.96 MeV: {reh.passes_bbn_t_rh})")
    print(f"T_eq (rho_R = rho_phi)     = {reh.t_eq_dynamical_gev * 1e3:.4f} MeV at N={reh.n_eq_crossover:.3f}")
    print(f"Max conservation residual  = {reh.conservation_residual_max:.3e}")
    print()
    print("=== 3. Baryogenesis & Barr-Zee EDM Benchmarks ===")
    print(
        f"Benchmark A (sphaleron): mu_BL={cp_res.mu_bl_gev:.3e} GeV, "
        f"eta_B={cp_res.eta_b_a_ode:.3e}, reaches_eta_B={cp_res.reaches_eta_b_a}"
    )
    print(
        f"Benchmark B (C_tH):      Delta_theta_t={cp_res.delta_theta_t:.3e}, "
        f"eta_B={cp_res.eta_b_b:.3e} (reaches={cp_res.reaches_eta_b_b}), "
        f"|d_e|={cp_res.d_e_barrzee_e_cm:.3e} e cm (passes_EDM={cp_res.passes_edm_bound_b}, "
        f"jointly_viable={cp_res.jointly_viable_b})"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
