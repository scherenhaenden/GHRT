#!/usr/bin/env python3
"""Sextic EFT validity diagnostics and renormalizable heavy-singlet UV completion."""
from __future__ import annotations

import argparse
from dataclasses import dataclass
import math
from pathlib import Path
import sys
from typing import Sequence

if __package__ in (None, ""):
    _REPO_ROOT = Path(__file__).resolve().parents[2]
    if str(_REPO_ROOT) not in sys.path:
        sys.path.insert(0, str(_REPO_ROOT))

from models import vpt_benchmark
from models import vpt_bounce_scan

PERTURBATIVE_UNITARITY_LAMBDA4 = 8.0 * math.pi**2 / 3.0
PERTURBATIVE_UNITARITY_G_STAR = 4.0 * math.pi
DEFAULT_CALIBRATION_A_VALUES = (0.005, 0.01, 0.02, 0.05, 0.10, 0.14, 0.16, 0.18)


@dataclass(frozen=True)
class SexticEFTDiagnostics:
    """EFT validity metrics for U_eff(y) = U_0 + E_*^4 (a y^2/2 - y^4/4 + y^6/6)."""

    a: float
    f_over_e_star: float
    e_star_ev: float
    f_ev: float
    lambda_4: float
    g_star: float
    lambda_6_ev: float
    lambda_6_over_e_star: float
    m_false_ev: float
    m_true_ev: float
    z_plus: float
    y_barrier: float
    y_true: float
    m_false_over_lambda6: float
    m_true_over_lambda6: float
    unitarity_satisfied: bool
    status: str


@dataclass(frozen=True)
class CalibrationPoint:
    """Thick-wall bounce calibration point paired with sextic EFT diagnostics."""

    a: float
    c_bounce: float
    r_dimless: float
    b_target: float
    f_over_e_star: float
    eft: SexticEFTDiagnostics


@dataclass(frozen=True)
class HeavySingletUVResult:
    """Tree-level heavy real singlet S UV completion matched to the sextic EFT."""

    a: float
    f_over_e_star: float
    e_star_ev: float
    m_s_ev: float
    mu_s_ev: float
    lambda_s_phi: float
    m_phi_ev: float
    lambda_phi: float
    lambda_eff: float
    c6_ev_minus2: float
    lambda_6_ev: float
    phi_true_ev: float
    s_eq_true_ev: float
    v_exact_true_ev4: float
    v_sextic_true_ev4: float
    truncation_error: float
    expansion_param_true: float
    m_phi_over_m_s: float
    m_true_over_m_s: float
    uv_valid: bool  # Static matching checks only

    @property
    def valley_kinetic_true(self) -> float:
        """Induced metric 1 + (dS_eq/dphi)^2 at the sextic minimum."""
        denominator = self.m_s_ev**2 + 0.5 * self.lambda_s_phi * self.phi_true_ev**2
        slope = -self.mu_s_ev * self.m_s_ev**2 * self.phi_true_ev / denominator**2
        return 1 + slope**2


def _require_positive_finite(name: str, value: float) -> None:
    if not math.isfinite(value) or value <= 0.0:
        raise ValueError(f"{name} must be finite and positive, got {value!r}")


def analyze_sextic_eft(
    a: float,
    f_over_e_star: float,
    e_star_ev: float = vpt_benchmark.E_STAR_EV,
) -> SexticEFTDiagnostics:
    """Evaluate EFT couplings, masses, cutoff Lambda_6, and validity status."""
    if not math.isfinite(a) or not 0.0 < a < 0.25:
        raise ValueError(f"a must lie in (0, 0.25), got {a!r}")
    _require_positive_finite("f_over_e_star", f_over_e_star)
    _require_positive_finite("e_star_ev", e_star_ev)

    disc = math.sqrt(1.0 - 4.0 * a)
    z_minus = (1.0 - disc) / 2.0
    z_plus = (1.0 + disc) / 2.0
    y_barrier = math.sqrt(z_minus)
    y_true = math.sqrt(z_plus)

    f_ev = f_over_e_star * e_star_ev
    lambda_4 = (1.0 / f_over_e_star) ** 4
    g_star = (1.0 / f_over_e_star) ** 2
    lambda_6_over_e_star = math.sqrt(6.0) * (f_over_e_star ** 3)
    lambda_6_ev = lambda_6_over_e_star * e_star_ev

    m_false_ev = math.sqrt(a) * (e_star_ev ** 2) / f_ev
    m_true_ev = math.sqrt(2.0 * z_plus * (2.0 * z_plus - 1.0)) * (e_star_ev ** 2) / f_ev

    m_false_over_lambda6 = m_false_ev / lambda_6_ev
    m_true_over_lambda6 = m_true_ev / lambda_6_ev

    unitarity_satisfied = (
        lambda_4 < PERTURBATIVE_UNITARITY_LAMBDA4
        and g_star < PERTURBATIVE_UNITARITY_G_STAR
    )
    max_mass_ratio = max(m_false_over_lambda6, m_true_over_lambda6)

    if unitarity_satisfied and y_true < 1.0 and max_mass_ratio < 0.3:
        status = "EFT_VALID"
    elif unitarity_satisfied and y_true < 1.0 and max_mass_ratio < 1.0:
        status = "EFT_MARGINAL"
    else:
        status = "EFT_BROKEN"

    return SexticEFTDiagnostics(
        a=a,
        f_over_e_star=f_over_e_star,
        e_star_ev=e_star_ev,
        f_ev=f_ev,
        lambda_4=lambda_4,
        g_star=g_star,
        lambda_6_ev=lambda_6_ev,
        lambda_6_over_e_star=lambda_6_over_e_star,
        m_false_ev=m_false_ev,
        m_true_ev=m_true_ev,
        z_plus=z_plus,
        y_barrier=y_barrier,
        y_true=y_true,
        m_false_over_lambda6=m_false_over_lambda6,
        m_true_over_lambda6=m_true_over_lambda6,
        unitarity_satisfied=unitarity_satisfied,
        status=status,
    )


def calibrate_eft_valid_window(
    a_values: Sequence[float] = DEFAULT_CALIBRATION_A_VALUES,
    eps: float = vpt_benchmark.EPS,
    e_star_ev: float = vpt_benchmark.E_STAR_EV,
    h_inf_ev: float = vpt_benchmark.H_INF_EV,
    h: float = 0.025,
    rmax: float = 600.0,
) -> list[CalibrationPoint]:
    """Calibrate f/E_* = (B_target / C(a))^(1/4) over a in (0, 3/16) and classify EFT."""
    _require_positive_finite("eps", eps)
    _require_positive_finite("e_star_ev", e_star_ev)
    _require_positive_finite("h_inf_ev", h_inf_ev)
    if e_star_ev <= h_inf_ev:
        raise ValueError("require e_star_ev > h_inf_ev for B_target > 0")

    b_target = 4.0 * math.log(e_star_ev / h_inf_ev) - math.log(eps)
    _require_positive_finite("b_target", b_target)
    results: list[CalibrationPoint] = []
    for a in a_values:
        c_bounce, r_dimless = vpt_bounce_scan.bounce(a, h=h, rmax=rmax)
        f_over_e_star = (b_target / c_bounce) ** 0.25
        eft = analyze_sextic_eft(a, f_over_e_star, e_star_ev=e_star_ev)
        results.append(
            CalibrationPoint(
                a=a,
                c_bounce=c_bounce,
                r_dimless=r_dimless,
                b_target=b_target,
                f_over_e_star=f_over_e_star,
                eft=eft,
            )
        )
    return results


def heavy_singlet_uv_completion(
    a: float = 0.020,
    f_over_e_star: float | None = None,
    e_star_ev: float = vpt_benchmark.E_STAR_EV,
    m_s_over_lambda6: float = 1.0,
    lambda_s_phi: float = 1.0,
    m_s_ev: float | None = None,
) -> HeavySingletUVResult:
    """Integrate out a heavy real singlet S at tree level and match to the sextic EFT.

    UV potential:
        V(phi, S) = 1/2 M_S^2 S^2 + 1/2 mu_S S phi^2 + 1/4 lambda_{S,phi} S^2 phi^2
                    + 1/2 m_phi^2 phi^2 + 1/4 lambda_phi phi^4

    Integrating out S via S_eq(phi) = -mu_S phi^2 / (2 (M_S^2 + 1/2 lambda_{S,phi} phi^2))
    yields at O(phi^6):
        lambda_eff = lambda_phi - mu_S^2 / (2 M_S^2) = -lambda_4,
        1 / Lambda_6^2 = c_6 / 2 = lambda_{S,phi} mu_S^2 / (16 M_S^4),
    where c_6 = lambda_{S,phi} mu_S^2 / (8 M_S^4) > 0.
    """
    if f_over_e_star is None:
        f_over_e_star = calibrate_eft_valid_window(
            a_values=(a,), e_star_ev=e_star_ev
        )[0].f_over_e_star

    _require_positive_finite("lambda_s_phi", lambda_s_phi)
    diag = analyze_sextic_eft(a, f_over_e_star, e_star_ev=e_star_ev)

    if m_s_ev is None:
        _require_positive_finite("m_s_over_lambda6", m_s_over_lambda6)
        m_s_ev = m_s_over_lambda6 * diag.lambda_6_ev
    else:
        _require_positive_finite("m_s_ev", m_s_ev)

    # Match 1/Lambda_6^2 = lambda_{S,phi} mu_S^2 / (16 M_S^4) = c_6 / 2.
    mu_s_ev = 4.0 * (m_s_ev ** 2) / (diag.lambda_6_ev * math.sqrt(lambda_s_phi))
    c6_ev_minus2 = lambda_s_phi * (mu_s_ev ** 2) / (8.0 * (m_s_ev ** 4))

    m_phi_ev = diag.m_false_ev
    lambda_eff = -diag.lambda_4
    lambda_phi = lambda_eff + (mu_s_ev ** 2) / (2.0 * (m_s_ev ** 2))

    phi_true_ev = diag.y_true * diag.f_ev
    denom_true = m_s_ev ** 2 + 0.5 * lambda_s_phi * (phi_true_ev ** 2)
    s_eq_true_ev = -mu_s_ev * (phi_true_ev ** 2) / (2.0 * denom_true)

    v_exact_true_ev4 = (
        0.5 * (m_phi_ev ** 2) * (phi_true_ev ** 2)
        + 0.25 * lambda_phi * (phi_true_ev ** 4)
        + 0.5 * (m_s_ev ** 2) * (s_eq_true_ev ** 2)
        + 0.5 * mu_s_ev * s_eq_true_ev * (phi_true_ev ** 2)
        + 0.25 * lambda_s_phi * (s_eq_true_ev ** 2) * (phi_true_ev ** 2)
    )
    v_sextic_true_ev4 = (
        0.5 * (m_phi_ev ** 2) * (phi_true_ev ** 2)
        + 0.25 * lambda_eff * (phi_true_ev ** 4)
        + 0.5 * c6_ev_minus2 * (phi_true_ev ** 6)
    )

    truncation_error = abs(v_exact_true_ev4 - v_sextic_true_ev4) / abs(v_sextic_true_ev4)
    expansion_param_true = (lambda_s_phi * (phi_true_ev ** 2)) / (2.0 * (m_s_ev ** 2))
    m_phi_over_m_s = m_phi_ev / m_s_ev
    m_true_over_m_s = diag.m_true_ev / m_s_ev

    uv_valid = (
        m_s_ev > diag.m_true_ev
        and m_s_ev > diag.m_false_ev
        and m_phi_over_m_s < 0.3
        and m_true_over_m_s < 0.3
        and lambda_phi > 0.0
        and lambda_phi < PERTURBATIVE_UNITARITY_LAMBDA4
        and lambda_s_phi < PERTURBATIVE_UNITARITY_LAMBDA4
        and expansion_param_true < 0.2
        and truncation_error < 0.05
    )

    return HeavySingletUVResult(
        a=a,
        f_over_e_star=f_over_e_star,
        e_star_ev=e_star_ev,
        m_s_ev=m_s_ev,
        mu_s_ev=mu_s_ev,
        lambda_s_phi=lambda_s_phi,
        m_phi_ev=m_phi_ev,
        lambda_phi=lambda_phi,
        lambda_eff=lambda_eff,
        c6_ev_minus2=c6_ev_minus2,
        lambda_6_ev=diag.lambda_6_ev,
        phi_true_ev=phi_true_ev,
        s_eq_true_ev=s_eq_true_ev,
        v_exact_true_ev4=v_exact_true_ev4,
        v_sextic_true_ev4=v_sextic_true_ev4,
        truncation_error=truncation_error,
        expansion_param_true=expansion_param_true,
        m_phi_over_m_s=m_phi_over_m_s,
        m_true_over_m_s=m_true_over_m_s,
        uv_valid=uv_valid,
    )


def conformal_factor(chi: float, m_scale: float) -> float:
    """Symmetron conformal coupling A(chi) = exp(chi^2 / (2 M^2))."""
    if not math.isfinite(chi):
        raise ValueError(f"chi must be finite, got {chi!r}")
    _require_positive_finite("m_scale", m_scale)
    return math.exp((chi * chi) / (2.0 * m_scale * m_scale))


def frame_transformed_cutoff(lambda_e: float, chi: float, m_scale: float) -> float:
    """Transform Einstein-frame cutoff Lambda_E to Jordan frame: Lambda_J = A(chi)^-1 Lambda_E."""
    _require_positive_finite("lambda_e", lambda_e)
    return lambda_e / conformal_factor(chi, m_scale)


def _parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="GHRT sextic EFT validity scan and heavy-singlet UV completion."
    )
    parser.add_argument(
        "--a",
        type=float,
        nargs="+",
        default=list(DEFAULT_CALIBRATION_A_VALUES),
        help="Dimensionless quadratic parameter(s) a in (0, 3/16).",
    )
    parser.add_argument(
        "--uv-a",
        type=float,
        default=0.020,
        help="Value of a used for the heavy-singlet UV completion check (default: 0.020).",
    )
    parser.add_argument(
        "--eps",
        type=float,
        default=vpt_benchmark.EPS,
        help=f"Target dimensionless decay rate epsilon (default: {vpt_benchmark.EPS}).",
    )
    parser.add_argument(
        "--rmax",
        type=float,
        default=600.0,
        help="Maximum shooting radius for bounce solver (default: 600.0).",
    )
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = _parse_args(argv)
    points = calibrate_eft_valid_window(
        a_values=args.a, eps=args.eps, rmax=args.rmax
    )

    print("Sextic EFT Thick-Wall Calibration Scan")
    print(
        f"{'a':>7s} {'C(a)':>11s} {'f/E_*':>8s} {'lam4':>10s} "
        f"{'m_f/L6':>10s} {'m_t/L6':>10s} {'y_true':>7s} {'status':>13s}"
    )
    for pt in points:
        d = pt.eft
        print(
            f"{pt.a:7.4f} {pt.c_bounce:11.4f} {pt.f_over_e_star:8.4f} "
            f"{d.lambda_4:10.3e} {d.m_false_over_lambda6:10.3e} "
            f"{d.m_true_over_lambda6:10.3e} {d.y_true:7.4f} {d.status:>13s}"
        )

    uv = heavy_singlet_uv_completion(a=args.uv_a)
    print("\nHeavy Singlet UV Completion")
    print(
        f"a={uv.a:.4f}, f/E_*={uv.f_over_e_star:.4f}, M_S={uv.m_s_ev:.4e} eV, "
        f"mu_S={uv.mu_s_ev:.4e} eV, lambda_phi={uv.lambda_phi:.4f}, "
        f"lambda_Sphi={uv.lambda_s_phi:.4f}"
    )
    print(
        f"m_phi/M_S={uv.m_phi_over_m_s:.4f}, m_true/M_S={uv.m_true_over_m_s:.4f}, "
        f"x_+={uv.expansion_param_true:.4f}, trunc_err={uv.truncation_error:.3%}, "
        f"static_uv_valid={uv.uv_valid}, Z_true={uv.valley_kinetic_true:.6f}"
    )

    diag_uv = analyze_sextic_eft(uv.a, uv.f_over_e_star, e_star_ev=uv.e_star_ev)
    chi_sample = uv.phi_true_ev
    m_scale = 10.0 * diag_uv.f_ev
    a_chi = conformal_factor(chi_sample, m_scale)
    lambda_j = frame_transformed_cutoff(diag_uv.lambda_6_ev, chi_sample, m_scale)
    m_true_j = diag_uv.m_true_ev / a_chi
    ratio_e = diag_uv.m_true_ev / diag_uv.lambda_6_ev
    ratio_j = m_true_j / lambda_j
    print("\nFrame Invariance Check")
    print(
        f"A(chi)={a_chi:.8f}, m_true/Lambda_6 (Einstein)={ratio_e:.12e}, "
        f"(Jordan)={ratio_j:.12e}, diff={abs(ratio_e - ratio_j):.3e}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
