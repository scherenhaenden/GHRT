#!/usr/bin/env python3
"""Candidate U-GHRT diagnostics: conformal clock, sextic switch and disformal matter.

Conventions:
  - Signature: (-, +, +, +)
  - Natural units: c = hbar = 1
  - Reduced Planck mass: M_Pl = (8 pi G)^(-1/2) = 2.435e18 GeV
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
import math
from typing import Tuple

if __package__:
    from .eft.radiative_stability import sm_1loop_symmetron_audit, sm_supertrace_m4_gev4
else:
    from pathlib import Path
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from models.eft.radiative_stability import sm_1loop_symmetron_audit, sm_supertrace_m4_gev4


# Physical constants in GeV / meV
M_PL_GEV: float = 2.435e18
E_STAR_MEV: float = 2.2404
# Cassini PPN bound on |gamma_PPN - 1| and corresponding xi_max
CASSINI_GAMMA_BOUND: float = 2.3e-5
XI_CASSINI_MAX: float = 5.75e-6

# Thick-wall EFT-valid VPT benchmark (a_eff = 0.020)
VPT_A_EFF_BENCHMARK: float = 0.020
VPT_F_OVER_E_BENCHMARK: float = 1.469

# Pure Z2 symmetron cosmological reference parameters
SYMMETRON_BARE_L: float = 0.685
SYMMETRON_Q0_NO_L: float = 0.50


@dataclass(frozen=True)
class KineticStabilityResult:
    """Result of the Einstein-frame kinetic matrix and disformal signature check."""

    eigenvalues: Tuple[float, float]
    no_ghost: bool
    delta: float
    lorentzian: bool
    matter_cone_squared: float
    m_star: float
    beta_dil: float

    @property
    def c_s_squared(self) -> float:
        """Legacy name for the matter cone only. See disformal_flrw for clock stability."""
        return self.matter_cone_squared


@dataclass(frozen=True)
class BianchiResidualResult:
    """Result of the homogeneous FLRW Bianchi / stress-energy exchange check."""

    div_t_scal: float
    div_t_sm: float
    total_residual: float
    conserved: bool


@dataclass(frozen=True)
class SymmetronVsUnifiedResult:
    """Comparison between pure Z2 symmetron and U-GHRT."""

    m_over_mpl: float
    symmetron_bare_l: float
    symmetron_q0_at_l0: float
    symmetron_delta_m_anom_ev: float
    symmetron_delta_ft: float
    symmetron_status: str
    unified_xi_max: float
    unified_m_star_over_mpl: float
    unified_beta_dil: float
    unified_a_eff: float
    unified_f_over_ef: float
    unified_lambda4: float
    unified_m_true_over_lambda6: float
    unified_status: str


def dilaton_scale_m_star(xi: float, m_pl: float = M_PL_GEV) -> float:
    """Canonical Einstein-frame dilaton scale M_* = M_Pl * sqrt(6 + 1/xi)."""
    if xi <= 0.0:
        raise ValueError("Nonminimal coupling xi must be strictly positive.")
    if m_pl <= 0.0:
        raise ValueError("Reduced Planck mass m_pl must be strictly positive.")
    return m_pl * math.sqrt(6.0 + 1.0 / xi)


def dilaton_conformal_factor(sigma: float, xi: float, m_pl: float = M_PL_GEV) -> float:
    """Conformal coupling factor A(sigma) = exp(sigma / M_*)."""
    m_star = dilaton_scale_m_star(xi, m_pl)
    return math.exp(sigma / m_star)


def vpt_potential(
    varphi: float,
    a_eff: float = VPT_A_EFF_BENCHMARK,
    f_scale: float = VPT_F_OVER_E_BENCHMARK * E_STAR_MEV,
    e_f: float = E_STAR_MEV,
) -> float:
    """Thick-wall sextic VPT potential V_PT(varphi, sigma) in meV^4."""
    if f_scale <= 0.0 or e_f <= 0.0:
        raise ValueError("f_scale and e_f must be positive.")
    y = varphi / f_scale
    y2 = y * y
    return (e_f ** 4) * (0.5 * a_eff * y2 - 0.25 * (y2 ** 2) + (1.0 / 6.0) * (y2 ** 3))


def kinetic_matrix_eigenvalues(
    xi: float,
    chi_val: float,
    m_pl: float = M_PL_GEV,
    d_disformal: float = 0.0,
    x_kin: float = 0.0,
    c_conf: float = 1.0,
) -> KineticStabilityResult:
    """Compute Einstein-frame field-space kinetic matrix K^E_{AB} eigenvalues and
    disformal Lorentzian determinant Delta = 1 - 2 D X / C on a homogeneous background.

    For F(chi) = xi * chi^2 and G_{AB} = delta_{AB}, the conformal transformation
    g_{mu nu} = (F / M_Pl^2) * tilde_g_{mu nu} yields:
        K^E_{chi chi} = (M_Pl^2 / (xi * chi^2)) * (1 + 6 * xi)
        K^E_{phi phi} =  M_Pl^2 / (xi * chi^2)
        K^E_{chi phi} = 0
    Both eigenvalues are strictly positive for xi > 0 and chi != 0.

    For the disformal matter metric tilde_g_{mu nu} = C g_{mu nu} + D d_mu sigma d_nu sigma
    with X = -(1/2) g^{mu nu} d_mu sigma d_nu sigma:
        Delta = 1 - 2 D X / C
        matter cone squared = Delta. No clock speed follows from the metric alone.
    Lorentzian signature continuously connected to C g_{mu nu} requires Delta > 0.
    """
    if x_kin < 0 or not all(map(math.isfinite, (xi, chi_val, m_pl, d_disformal, x_kin, c_conf))):
        raise ValueError("Require finite parameters and homogeneous X >= 0")
    if xi <= 0.0:
        raise ValueError("xi must be > 0 for positive Einstein-frame kinetic eigenvalues.")
    if chi_val == 0.0:
        raise ValueError("chi_val must be non-zero (F(chi) = xi chi^2 = 0 is singular).")
    if m_pl <= 0.0:
        raise ValueError("m_pl must be > 0.")
    if c_conf <= 0.0:
        raise ValueError("Conformal factor c_conf must be > 0.")

    f_val = xi * (chi_val ** 2)
    lambda_phi = (m_pl ** 2) / f_val
    lambda_chi = lambda_phi * (1.0 + 6.0 * xi)
    eigenvalues = (lambda_chi, lambda_phi)

    u_dis = (2.0 * d_disformal * x_kin) / c_conf
    delta = 1.0 - u_dis
    lorentzian = delta > 0.0
    m_star = dilaton_scale_m_star(xi, m_pl)
    beta_dil = m_pl / m_star  # sqrt(xi / (1 + 6*xi))
    no_ghost = (lambda_chi > 0.0) and (lambda_phi > 0.0) and lorentzian

    return KineticStabilityResult(
        eigenvalues=eigenvalues,
        no_ghost=no_ghost,
        delta=delta,
        lorentzian=lorentzian,
        matter_cone_squared=delta,
        m_star=m_star,
        beta_dil=beta_dil,
    )


@dataclass(frozen=True)
class DisformalResult:
    """Einstein-frame homogeneous transfer and canonical matter principal parts."""

    delta: float
    source: float
    sigma_ddot: float
    rho_dot: float
    residual: float
    clock_kinetic: float
    clock_gradient: float
    clock_speed_squared: float


def disformal_flrw(*, alpha: float, c: float, d: float, velocity: float,
                    rho: float, pressure: float, hubble: float, slope: float) -> DisformalResult:
    """Constant D=d, C=c, alpha=C'/(2C). rho and pressure are Einstein-frame values.

    The exchange law assumes a conserved Jordan fluid. The principal coefficients
    describe a canonical clock and one disformally coupled canonical matter scalar.
    """
    if not all(map(math.isfinite, (alpha, c, d, velocity, rho, pressure, hubble, slope))):
        raise ValueError("Require finite local FLRW data")
    if c <= 0 or rho < 0:
        raise ValueError("Require C > 0 and nonnegative density")
    ratio = d / c
    delta = 1 - ratio * velocity**2
    if delta <= 0 or delta + ratio * rho <= 0:
        raise ValueError("Degenerate matter metric or nonpositive clock kinetic term")
    kinetic = 1 + ratio * rho / delta
    gradient = 1 - ratio * pressure / delta
    source = (alpha * (3 * pressure - rho) + ratio * (
        3 * hubble * velocity * (rho + pressure) + rho * (slope + 2 * alpha * velocity**2)
    )) / (delta + ratio * rho)
    acceleration = source - 3 * hubble * velocity - slope

    # Differentiate rho=C^2 rho_J/sqrt(Delta) using Jordan continuity.
    # This route is independent of substituting -Q * velocity for the transfer.
    delta_dot = -2 * ratio * velocity * (acceleration - alpha * velocity**2)
    rho_dot = (4 * alpha * velocity - 0.5 * delta_dot / delta) * rho - (
        3 * (hubble + alpha * velocity) * (rho + pressure / delta)
    )
    residual = rho_dot + 3 * hubble * (rho + pressure) + velocity * source
    return DisformalResult(delta, source, acceleration, rho_dot, residual, kinetic,
                            gradient, gradient / kinetic)


def eom_phi_ddot(
    alpha: float,
    t_sm: float,
    phi_dot: float,
    v_phi: float,
    hubble: float,
) -> float:
    """Compute scalar acceleration phi_ddot from the FLRW equation of motion:
    phi_ddot + 3 H phi_dot + V_{,phi} = alpha * T_SM.
    """
    return -3.0 * hubble * phi_dot - v_phi + alpha * t_sm


def bianchi_exchange_residual(
    alpha: float,
    t_sm: float,
    phi_dot: float,
    v_phi: float,
    phi_ddot: float,
    hubble: float,
    tol: float = 1e-14,
) -> BianchiResidualResult:
    """Verify exact cancellation of nabla_mu T_scal^{mu 0} + nabla_mu T_SM^{mu 0} = 0
    in homogeneous FLRW with signature (-, +, +, +):
        div_t_scal = phi_dot * (phi_ddot + 3 H phi_dot + V_{,phi})
        div_t_sm   = -alpha * T_SM * phi_dot
    """
    div_t_scal = phi_dot * (phi_ddot + 3.0 * hubble * phi_dot + v_phi)
    div_t_sm = -alpha * t_sm * phi_dot
    total_residual = div_t_scal + div_t_sm
    inner_scale = max(abs(phi_ddot), abs(3.0 * hubble * phi_dot), abs(v_phi), abs(alpha * t_sm))
    scale = max(abs(div_t_scal), abs(div_t_sm), abs(phi_dot) * inner_scale)
    conserved = abs(total_residual) <= tol * scale
    return BianchiResidualResult(
        div_t_scal=div_t_scal,
        div_t_sm=div_t_sm,
        total_residual=total_residual,
        conserved=conserved,
    )


@dataclass(frozen=True)
class PortalResponse:
    """Higgs-generated fermion mass response on the broken Jordan branch."""

    vev: float
    dlog_mass: float
    coupling_for_cancellation: float
    max_untuned_coupling: float


def portal_response(*, chi: float, scale: float, portal: float, scalar_mass: float,
                    vev0: float = 246.0, higgs_mass: float = 125.1) -> PortalResponse:
    """Mass derivative in inverse GeV with chi, scale and masses in GeV.

    A = exp(chi^2/(2 scale^2)). The last two couplings refer to the leading
    response at chi = 0 and to the direct tree-level shift at that point.
    """
    if not all(map(math.isfinite, (chi, scale, portal, scalar_mass, vev0, higgs_mass))):
        raise ValueError("Require finite portal parameters")
    if min(scale, scalar_mass, vev0, higgs_mass) <= 0:
        raise ValueError("Require positive scales and masses")
    mu2 = 0.5 * higgs_mass**2
    broken = mu2 - 0.5 * portal * chi**2
    if broken <= 0:
        raise ValueError("Outside the broken branch")
    return PortalResponse(vev0 * math.sqrt(broken / mu2),
                          chi * (1 / scale**2 - portal / (2 * broken)),
                          2 * mu2 / scale**2, 2 * (scalar_mass / vev0)**2)


def compare_symmetron_vs_unified(m_over_mpl: float = 1e-4) -> SymmetronVsUnifiedResult:
    """Contrast pure Z2 symmetron vs U-GHRT:
    - The reference Z2 model adopts L=0.685. The dust-only q0=0.5 is a comparison.
      Use the shared transition-epoch calibration to compute the
      SM 1-loop trace-anomaly radiative shift Delta_FT ~ 10^52 (VALID_EFT_TUNED).
    - The reference U-GHRT point passes a static sextic hierarchy test.
      PPN and a field-dependent subtraction scale cannot establish naturalness.
    """
    if m_over_mpl <= 0.0:
        raise ValueError("m_over_mpl must be > 0.")

    audit = sm_1loop_symmetron_audit(m_over_mpl)
    delta_m_anom_ev = math.sqrt(audit.delta_m_chi2_anom_ev2)

    xi = XI_CASSINI_MAX
    m_star_over_mpl = math.sqrt(6.0 + 1.0 / xi)
    beta_dil = 1.0 / m_star_over_mpl

    a_eff = VPT_A_EFF_BENCHMARK
    f_over_ef = VPT_F_OVER_E_BENCHMARK
    lambda4 = (1.0 / f_over_ef) ** 4
    y_true2 = 0.5 * (1.0 + math.sqrt(1.0 - 4.0 * a_eff))
    w_pp_true = a_eff - 3.0 * y_true2 + 5.0 * (y_true2 ** 2)
    m_true_over_lambda6 = math.sqrt(w_pp_true / 6.0) * lambda4

    return SymmetronVsUnifiedResult(
        m_over_mpl=m_over_mpl,
        symmetron_bare_l=SYMMETRON_BARE_L,
        symmetron_q0_at_l0=SYMMETRON_Q0_NO_L,
        symmetron_delta_m_anom_ev=delta_m_anom_ev,
        symmetron_delta_ft=audit.delta_ft,
        symmetron_status=audit.status,
        unified_xi_max=xi,
        unified_m_star_over_mpl=m_star_over_mpl,
        unified_beta_dil=beta_dil,
        unified_a_eff=a_eff,
        unified_f_over_ef=f_over_ef,
        unified_lambda4=lambda4,
        unified_m_true_over_lambda6=m_true_over_lambda6,
        unified_status="NATURALNESS_OPEN + STATIC_EFT_VALID",
    )


def main() -> int:
    parser = argparse.ArgumentParser(
        description="U-GHRT Unified Action stability, Bianchi conservation, and comparison checks."
    )
    parser.add_argument("--xi", type=float, default=XI_CASSINI_MAX, help="Dilaton nonminimal coupling xi")
    parser.add_argument("--chi", type=float, default=M_PL_GEV / math.sqrt(XI_CASSINI_MAX), help="Jordan scalar VEV chi [GeV]")
    parser.add_argument("--d-disformal", type=float, default=0.0, help="Disformal coupling D = M_dis^-4 [GeV^-4]")
    parser.add_argument("--x-kin", type=float, default=0.0, help="Kinetic invariant X = -1/2 (d sigma)^2 [GeV^4]")
    parser.add_argument("--c-conf", type=float, default=1.0, help="Conformal factor C = A^2")
    parser.add_argument("--m-over-mpl", type=float, default=1e-4, help="Symmetron M / M_Pl ratio for comparison")
    args = parser.parse_args()

    kin = kinetic_matrix_eigenvalues(
        xi=args.xi,
        chi_val=args.chi,
        m_pl=M_PL_GEV,
        d_disformal=args.d_disformal,
        x_kin=args.x_kin,
        c_conf=args.c_conf,
    )

    # Representative FLRW Bianchi check using canonical dilaton coupling alpha = 1 / M_*
    alpha = 1.0 / kin.m_star
    t_sm = -1.2e-47  # ~ -rho_m0 in GeV^4
    phi_dot = 2.5e-42
    v_phi = -1.0e-68
    hubble = 1.44e-42  # H0 ~ 67.4 km/s/Mpc in GeV
    phi_ddot = eom_phi_ddot(alpha, t_sm, phi_dot, v_phi, hubble)
    bianchi = bianchi_exchange_residual(alpha, t_sm, phi_dot, v_phi, phi_ddot, hubble)

    comp = compare_symmetron_vs_unified(m_over_mpl=args.m_over_mpl)

    print("=== U-GHRT Unified Action Diagnostic ===")
    print(f"Sector A (Dilaton): xi = {args.xi:.3e} (reference {XI_CASSINI_MAX:.2e}), M_* = {kin.m_star:.4e} GeV, beta_dil = {kin.beta_dil:.4e}")
    print(f"Conformal kinetic sector only K^E: ({kin.eigenvalues[0]:.6e}, {kin.eigenvalues[1]:.6e}), no_ghost={kin.no_ghost}")
    print(f"Disformal signature: Delta={kin.delta:.6f}, Lorentzian={kin.lorentzian}, matter_cone^2={kin.matter_cone_squared:.6f}")
    print(f"Conformal Bianchi FLRW check (D=0): div_T_scal={bianchi.div_t_scal:.6e}, div_T_SM={bianchi.div_t_sm:.6e}, residual={bianchi.total_residual:.3e}, conserved={bianchi.conserved}")
    example = disformal_flrw(alpha=0.1, c=1, d=1, velocity=0.5, rho=2, pressure=1,
                              hubble=0.7, slope=0.25)
    print(f"Disformal counterexample (fixed units): Delta={example.delta:.4g} "
          f"clock_speed^2={example.clock_speed_squared:.6g} residual={example.residual:.3g}")
    audit = sm_1loop_symmetron_audit(args.m_over_mpl)
    portal = portal_response(chi=0, scale=audit.m_gev, portal=0, scalar_mass=audit.mu_ev * 1e-9)
    print(f"Jordan Higgs portal near zero: cancellation={portal.coupling_for_cancellation:.5g} "
          f"tree limit={portal.max_untuned_coupling:.5g} "
          f"ratio={portal.max_untuned_coupling / portal.coupling_for_cancellation:.5g}")
    print("--- Symmetron vs U-GHRT ---")
    print(f"Pure Z2 Symmetron (M/M_Pl={comp.m_over_mpl:.1e}): reference L={comp.symmetron_bare_l}, dust q0=+{comp.symmetron_q0_at_l0:.2f}, dm_anom={comp.symmetron_delta_m_anom_ev:.3e} eV, Delta_FT={comp.symmetron_delta_ft:.3e} [{comp.symmetron_status}]")
    print(f"U-GHRT: a_eff={comp.unified_a_eff:.3f}, F/E_F={comp.unified_f_over_ef:.3f}, lambda_4={comp.unified_lambda4:.3f}, m_true/Lambda_6={comp.unified_m_true_over_lambda6:.3f} [{comp.unified_status}]")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
