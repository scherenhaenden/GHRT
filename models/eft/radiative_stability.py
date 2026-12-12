#!/usr/bin/env python3
"""EFT radiative stability and Gate G3 audit for GHRT architectures.

Stdlib-only implementation covering:
1. SM 1-loop Coleman-Weinberg & trace-anomaly mass shift on A(chi) = exp(chi^2/(2M^2))
   and sweep over research/expansion-screening-2026-12-12/conjunto.csv.
2. Architecture 1: Scale-invariant Higgs-dilaton window vs. Cassini PPN bound.
3. Architecture 4: Shift-symmetric pNGB + pure disformal coupling.
4. Two-field clock-switch cross-loop mass bound with a reference energy of 5.96 MeV.
5. Unified Gate G3 evaluator.
"""
from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
import math
from pathlib import Path
from typing import Any

# Physical constants (consistent with models/vpt_benchmark.py and research/expansion-screening-2026-12-12)
HBAR_EV_S = 6.582_119_569e-16
MPC_M = 3.085_677_581_491_367e22
MPL_REDUCED_EV = 2.435e27
MPL_REDUCED_GEV = 2.435e18
GEV_TO_EV = 1.0e9
MEV_TO_EV = 1.0e6

# Reference symmetron cosmology parameters
OMEGA_M_REF = 0.315
A_STAR_REF = 0.25
H_REF_KM_S_MPC = 67.4

# Standard Model spectrum: (name, mass_gev, spin_statistics_multiplicity n_i)
SM_SPECTRUM_GEV: tuple[tuple[str, float, int], ...] = (
    ("t", 172.76, -12),
    ("W", 80.377, 6),
    ("Z", 91.1876, 3),
    ("H", 125.25, 1),
    ("b", 4.18, -12),
    ("tau", 1.777, -4),
)

# Gate G3 statuses
STATUS_OPEN = "NATURALNESS_OPEN"
STATUS_PASS_NATURAL = "PASS_NATURAL"
STATUS_VALID_EFT_TUNED = "VALID_EFT_TUNED"
STATUS_EFT_BROKEN = "EFT_BROKEN"
STATUS_EXCLUDED_CASSINI = "EXCLUDED_CASSINI"

VALID_G3_STATUSES = frozenset(
    {
        STATUS_OPEN,
        STATUS_PASS_NATURAL,
        STATUS_VALID_EFT_TUNED,
        STATUS_EFT_BROKEN,
        STATUS_EXCLUDED_CASSINI,
    }
)

# Experimental / EFT thresholds
CASSINI_GAMMA_BOUND = 2.3e-5
HIGGS_DILATON_XI_PASS_MAX = CASSINI_GAMMA_BOUND / (4 - 8 * CASSINI_GAMMA_BOUND)
HIGGS_DILATON_BETA_PASS_MAX = math.sqrt(CASSINI_GAMMA_BOUND / (4 - 2 * CASSINI_GAMMA_BOUND))
M_DIS_COLLIDER_MIN_EV = 100.0 * GEV_TO_EV  # 100 GeV in eV
T_RH_MIN_EV = 5.96 * MEV_TO_EV  # 5.96 MeV in eV

DEFAULT_CONJUNTO_CSV = (
    Path(__file__).resolve().parents[2]
    / "research"
    / "expansion-screening-2026-12-12"
    / "conjunto.csv"
)


@dataclass(frozen=True)
class GateG3Result:
    """Unified Gate G3 evaluation result."""

    status: str
    delta_ft: float | None
    rationale: str
    architecture: str = "generic"


@dataclass(frozen=True)
class SymmetronLoopAudit:
    """Result of SM 1-loop Coleman-Weinberg & trace-anomaly audit on A(chi)=exp(chi^2/(2M^2))."""

    m_over_mpl: float
    m_gev: float
    mu_ev: float
    str_m4_gev4: float
    delta_m_chi2_anom_ev2: float
    delta_ft: float
    eft_valid: bool
    status: str
    rationale: str


@dataclass(frozen=True)
class HiggsDilatonAudit:
    """Result of Architecture 1 (scale-invariant Higgs-dilaton) PPN & naturalness audit."""

    xi: float
    beta_dil: float
    abs_gamma_ppn_minus_1: float
    cassini_bound: float
    passes_cassini: bool
    delta_ft: float | None
    status: str
    rationale: str


@dataclass(frozen=True)
class PngbDisformalAudit:
    """Result of Architecture 4 (shift-symmetric pNGB + pure disformal coupling) audit."""

    f_a_ev: float
    m_dis_ev: float
    lambda_de_ev: float
    chi_dot_ev2: float
    m_chi_ev: float
    lorentzian_delta: float
    lorentzian_ok: bool
    collider_bbn_safe: bool  # Legacy name for the illustrative scale cut
    delta_ft: float | None
    status: str
    rationale: str


@dataclass(frozen=True)
class ClockSwitchCrossLoopAudit:
    """Result of two-field clock-switch cross-loop naturalness audit."""

    m_chi_ev: float
    m_phi_ev: float
    chi_c_ev: float
    kappa_over_ahigh: float
    delta_m_chi2_phi_loop_ev2: float
    delta_ft: float
    m_phi_max_natural_ev: float
    t_rh_max_natural_ev: float  # Legacy mass proxy, no temperature calculation
    t_rh_min_required_ev: float
    passes_trh_bound: bool  # Only compares the mass ceiling to a reference energy
    status: str
    rationale: str


def h_ref_ev(h_ref_km_s_mpc: float = H_REF_KM_S_MPC) -> float:
    """Convert Hubble reference parameter from km/s/Mpc to eV."""
    if h_ref_km_s_mpc <= 0.0:
        raise ValueError("h_ref_km_s_mpc must be positive")
    h_s_inv = h_ref_km_s_mpc * 1000.0 / MPC_M
    return HBAR_EV_S * h_s_inv


def sm_supertrace_m4_gev4() -> float:
    """Compute STr(m_SM^4) = sum_i n_i m_i^4 in GeV^4."""
    return sum(n_i * (m_gev ** 4) for _, m_gev, n_i in SM_SPECTRUM_GEV)


def sm_1loop_symmetron_audit(
    m_over_mpl: float = 3.0e-4,
    *,
    mu_ev: float | None = None,
    omega_m: float = OMEGA_M_REF,
    a_star: float = A_STAR_REF,
    h_ref_km_s_mpc: float = H_REF_KM_S_MPC,
) -> SymmetronLoopAudit:
    """Audit 1-loop SM trace-anomaly mass shift on A(chi) = exp(chi^2/(2M^2)).

    Uses delta_m_{chi,anom}^2 = |STr(m_SM^4)| / (32 * pi^2 * M^2) and
    Delta_FT = |delta_m_{chi,anom}^2| / mu^2.
    """
    if m_over_mpl <= 0.0:
        raise ValueError("m_over_mpl must be positive")
    if omega_m <= 0.0 or a_star <= 0.0:
        raise ValueError("omega_m and a_star must be positive")

    m_gev = m_over_mpl * MPL_REDUCED_GEV
    m_ev = m_over_mpl * MPL_REDUCED_EV

    if mu_ev is None:
        h_ev = h_ref_ev(h_ref_km_s_mpc)
        mu2_ev2 = (3.0 * omega_m / (a_star ** 3 * (m_over_mpl ** 2))) * (h_ev ** 2)
        mu_ev_val = math.sqrt(mu2_ev2)
    else:
        if mu_ev <= 0.0:
            raise ValueError("mu_ev must be positive")
        mu_ev_val = mu_ev
        mu2_ev2 = mu_ev_val ** 2

    str_m4_gev4 = sm_supertrace_m4_gev4()
    str_m4_ev4 = abs(str_m4_gev4) * (GEV_TO_EV ** 4)
    delta_m_chi2_anom_ev2 = str_m4_ev4 / (32.0 * (math.pi ** 2) * (m_ev ** 2))
    delta_ft = delta_m_chi2_anom_ev2 / mu2_ev2

    m_top_gev = SM_SPECTRUM_GEV[0][1]
    eft_valid = m_gev > m_top_gev

    if not eft_valid:
        status = STATUS_EFT_BROKEN
        rationale = (
            f"Symmetron cutoff M={m_gev:.3e} GeV does not exceed m_t={m_top_gev:.2f} GeV; "
            "SM-coupled EFT breaks down."
        )
    elif delta_ft <= 1.0:
        status = STATUS_PASS_NATURAL
        rationale = (
            f"SM 1-loop trace-anomaly shift Delta_FT={delta_ft:.3e} <= 1 "
            f"at M={m_gev:.3e} GeV."
        )
    else:
        status = STATUS_VALID_EFT_TUNED
        rationale = (
            f"EFT valid (M={m_gev:.3e} GeV >> m_t), but SM 1-loop trace-anomaly shift "
            f"requires fine-tuning Delta_FT={delta_ft:.3e} >> 1."
        )

    return SymmetronLoopAudit(
        m_over_mpl=m_over_mpl,
        m_gev=m_gev,
        mu_ev=mu_ev_val,
        str_m4_gev4=str_m4_gev4,
        delta_m_chi2_anom_ev2=delta_m_chi2_anom_ev2,
        delta_ft=delta_ft,
        eft_valid=eft_valid,
        status=status,
        rationale=rationale,
    )


def audit_conjunto_sweep(
    csv_path: Path | str | None = None,
) -> list[SymmetronLoopAudit]:
    """Read M_Mpl points from conjunto.csv and audit SM 1-loop Delta_FT(M) for each."""
    path = Path(csv_path) if csv_path is not None else DEFAULT_CONJUNTO_CSV
    results: list[SymmetronLoopAudit] = []
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None or "M_Mpl" not in reader.fieldnames:
            raise ValueError(f"Expected 'M_Mpl' column in {path}")
        for row in reader:
            m_over_mpl = float(row["M_Mpl"])
            results.append(sm_1loop_symmetron_audit(m_over_mpl=m_over_mpl))
    return results


def higgs_dilaton_audit(xi: float) -> HiggsDilatonAudit:
    """Audit Architecture 1: Scale-invariant Higgs-dilaton window vs. Cassini bound.

    Computes beta_dil(xi) = sqrt(xi / (1 + 6*xi)) and
    |gamma_PPN - 1| = 4*beta_dil^2 / (1 + 2*beta_dil^2).
    """
    if not math.isfinite(xi) or xi < 0.0:
        raise ValueError("xi must be non-negative")

    beta_dil = math.sqrt(xi / (1.0 + 6.0 * xi))
    beta2 = beta_dil ** 2
    abs_gamma_minus_1 = (4.0 * beta2) / (1.0 + 2.0 * beta2)
    passes_cassini = xi <= HIGGS_DILATON_XI_PASS_MAX

    # Even if the logarithm is constant, A^4 times a vacuum term has curvature.
    delta_ft = None
    if passes_cassini:
        status = STATUS_OPEN
        rationale = (
            f"|gamma_PPN-1|={abs_gamma_minus_1:.6e} meets the chosen PPN threshold. "
            "Fixed Jordan masses leave A^4 vacuum sensitivity. Shift protection unproved."
        )
    else:
        status = STATUS_EXCLUDED_CASSINI
        rationale = (
            f"xi={xi:.8g} > {HIGGS_DILATON_XI_PASS_MAX:.8g} yields "
            f"|gamma_PPN-1|={abs_gamma_minus_1:.4e} > Cassini bound {CASSINI_GAMMA_BOUND:.1e}."
        )

    return HiggsDilatonAudit(
        xi=xi,
        beta_dil=beta_dil,
        abs_gamma_ppn_minus_1=abs_gamma_minus_1,
        cassini_bound=CASSINI_GAMMA_BOUND,
        passes_cassini=passes_cassini,
        delta_ft=delta_ft,
        status=status,
        rationale=rationale,
    )


def pngb_disformal_audit(
    f_a_ev: float,
    m_dis_ev: float,
    lambda_de_ev: float,
    chi_dot_ev2: float,
) -> PngbDisformalAudit:
    """Audit Architecture 4: Shift-symmetric pNGB + pure disformal coupling.

    Checks:
    - Lorentzian domain: Delta = 1 - chi_dot^2 / M_dis^4 > 0
    - Assume a shift-preserving regulator and no other nonderivative operators.
    - Illustrative scale cut: M_dis >= 100 GeV (1e11 eV)
    """
    if not all(math.isfinite(v) for v in (f_a_ev, m_dis_ev, lambda_de_ev, chi_dot_ev2)):
        raise ValueError("Require finite pNGB parameters")
    if f_a_ev <= 0.0 or m_dis_ev <= 0.0 or lambda_de_ev <= 0.0:
        raise ValueError("f_a_ev, m_dis_ev, and lambda_de_ev must be positive")

    m_chi_ev = (lambda_de_ev ** 2) / f_a_ev
    lorentzian_delta = 1.0 - (chi_dot_ev2 ** 2) / (m_dis_ev ** 4)
    lorentzian_ok = lorentzian_delta > 0.0
    collider_bbn_safe = m_dis_ev >= M_DIS_COLLIDER_MIN_EV
    eft_hierarchy_ok = f_a_ev >= lambda_de_ev and m_chi_ev < m_dis_ev

    # The derivative-only matter action assumes a shift symmetry. No loop ratio was computed.
    delta_ft = None

    if not lorentzian_ok:
        status = STATUS_EFT_BROKEN
        rationale = (
            f"Lorentzian domain violated: Delta = 1 - chi_dot^2/M_dis^4 = "
            f"{lorentzian_delta:.4e} <= 0."
        )
    elif not eft_hierarchy_ok:
        status = STATUS_EFT_BROKEN
        rationale = (
            f"pNGB EFT hierarchy violated (f_a={f_a_ev:.3e} eV, "
            f"Lambda_DE={lambda_de_ev:.3e} eV, m_chi={m_chi_ev:.3e} eV, M_dis={m_dis_ev:.3e} eV)."
        )
    elif not collider_bbn_safe:
        status = STATUS_EFT_BROKEN
        rationale = (
            f"Disformal scale M_dis={m_dis_ev / GEV_TO_EV:.3e} GeV < 100 GeV "
            "falls below the illustrative scale cut."
        )
    else:
        status = STATUS_PASS_NATURAL
        rationale = (
            f"Lorentzian Delta={lorentzian_delta:.6f} > 0, M_dis={m_dis_ev / GEV_TO_EV:.3e} GeV >= 100 GeV, "
            f"m_chi={m_chi_ev:.3e} eV with derivative-only matter couplings assumed. No numerical tuning estimate."
        )

    return PngbDisformalAudit(
        f_a_ev=f_a_ev,
        m_dis_ev=m_dis_ev,
        lambda_de_ev=lambda_de_ev,
        chi_dot_ev2=chi_dot_ev2,
        m_chi_ev=m_chi_ev,
        lorentzian_delta=lorentzian_delta,
        lorentzian_ok=lorentzian_ok,
        collider_bbn_safe=collider_bbn_safe,
        delta_ft=delta_ft,
        status=status,
        rationale=rationale,
    )


def clock_switch_cross_loop_audit(
    m_chi_ev: float,
    m_phi_ev: float,
    chi_c_ev: float,
    kappa_over_ahigh: float,
) -> ClockSwitchCrossLoopAudit:
    """Audit two-field clock-switch cross-loop naturalness bound.

    Computes |delta m_chi^2|_{phi-loop} = (kappa / a_high) * m_phi^4 / (16 * pi^2 * chi_c^2)
    and compares the mass ceiling to a reference energy. No temperature is computed.
    """
    if not all(math.isfinite(v) for v in (m_chi_ev, m_phi_ev, chi_c_ev, kappa_over_ahigh)):
        raise ValueError("Require finite clock and switch parameters")
    if m_chi_ev <= 0.0 or chi_c_ev <= 0.0:
        raise ValueError("m_chi_ev and chi_c_ev must be positive")
    if m_phi_ev < 0.0 or kappa_over_ahigh < 0.0:
        raise ValueError("m_phi_ev and kappa_over_ahigh must be non-negative")

    if kappa_over_ahigh == 0.0:
        delta_m_chi2 = 0.0
        delta_ft = 0.0
        m_phi_max = math.inf
    else:
        delta_m_chi2 = (
            kappa_over_ahigh * (m_phi_ev ** 4) / (16.0 * (math.pi ** 2) * (chi_c_ev ** 2))
        )
        delta_ft = delta_m_chi2 / (m_chi_ev ** 2)
        m_phi_max = (
            (16.0 * (math.pi ** 2) * (m_chi_ev ** 2) * (chi_c_ev ** 2)) / kappa_over_ahigh
        ) ** 0.25

    passes_trh_bound = m_phi_max > T_RH_MIN_EV

    if delta_ft <= 1.0:
        status = STATUS_PASS_NATURAL
        rationale = (
            f"Cross-loop Delta_FT={delta_ft:.3e} <= 1. Natural mass ceiling "
            f"m_phi,max = {m_phi_max / MEV_TO_EV:.3e} MeV. Thermal history unspecified."
        )
    else:
        status = STATUS_VALID_EFT_TUNED
        rationale = (
            f"Cross-loop Delta_FT={delta_ft:.3e}; naturalness ceiling "
            f"m_phi,max = {m_phi_max / MEV_TO_EV:.3e} MeV "
            "with no temperature inferred."
        )

    return ClockSwitchCrossLoopAudit(
        m_chi_ev=m_chi_ev,
        m_phi_ev=m_phi_ev,
        chi_c_ev=chi_c_ev,
        kappa_over_ahigh=kappa_over_ahigh,
        delta_m_chi2_phi_loop_ev2=delta_m_chi2,
        delta_ft=delta_ft,
        m_phi_max_natural_ev=m_phi_max,
        t_rh_max_natural_ev=m_phi_max,
        t_rh_min_required_ev=T_RH_MIN_EV,
        passes_trh_bound=passes_trh_bound,
        status=status,
        rationale=rationale,
    )


def evaluate_g3_status(
    audit_result: Any = None,
    *,
    architecture: str | None = None,
    delta_ft: float | None = None,
    eft_valid: bool = True,
    cassini_ok: bool = True,
    rationale: str = "",
    **kwargs: Any,
) -> GateG3Result:
    """Unified Gate G3 evaluator returning structured status, delta_ft, and rationale."""
    if audit_result is not None:
        if isinstance(audit_result, GateG3Result):
            return audit_result
        if isinstance(audit_result, SymmetronLoopAudit):
            arch = architecture or "symmetron_1loop"
        elif isinstance(audit_result, HiggsDilatonAudit):
            arch = architecture or "higgs_dilaton"
        elif isinstance(audit_result, PngbDisformalAudit):
            arch = architecture or "pngb_disformal"
        elif isinstance(audit_result, ClockSwitchCrossLoopAudit):
            arch = architecture or "clock_switch"
        else:
            raise TypeError(f"Unsupported audit_result type: {type(audit_result).__name__}")
        return GateG3Result(
            status=audit_result.status,
            delta_ft=audit_result.delta_ft,
            rationale=audit_result.rationale,
            architecture=arch,
        )

    if architecture is not None and kwargs:
        dispatch = {
            "symmetron_1loop": sm_1loop_symmetron_audit,
            "higgs_dilaton": higgs_dilaton_audit,
            "pngb_disformal": pngb_disformal_audit,
            "clock_switch": clock_switch_cross_loop_audit,
        }
        if architecture not in dispatch:
            raise ValueError(f"Unknown architecture '{architecture}'")
        result = dispatch[architecture](**kwargs)
        return evaluate_g3_status(result, architecture=architecture)

    if delta_ft is None:
        raise ValueError("Provide either audit_result, architecture+kwargs, or delta_ft")
    if not math.isfinite(delta_ft) or delta_ft < 0.0:
        raise ValueError("delta_ft must be non-negative")

    if not eft_valid:
        status = STATUS_EFT_BROKEN
    elif not cassini_ok:
        status = STATUS_EXCLUDED_CASSINI
    elif delta_ft <= 1.0:
        status = STATUS_PASS_NATURAL
    else:
        status = STATUS_VALID_EFT_TUNED

    return GateG3Result(
        status=status,
        delta_ft=delta_ft,
        rationale=rationale or f"Gate G3 evaluated with Delta_FT={delta_ft:.3e}.",
        architecture=architecture or "generic",
    )


def _format_report(conjunto_path: Path, xi: float) -> str:
    lines: list[str] = []
    lines.append("GHRT Gate G3: Radiative Stability & EFT Audit")
    lines.append("=" * 64)

    str_m4 = sm_supertrace_m4_gev4()
    lines.append(f"SM STr(m^4) = {str_m4:.6e} GeV^4")
    lines.append("")

    lines.append("[1] SM 1-Loop Symmetron Sweep (conjunto.csv)")
    sweep = audit_conjunto_sweep(conjunto_path)
    for row in sweep:
        g3 = evaluate_g3_status(row)
        lines.append(
            f"  M/M_Pl={row.m_over_mpl:<8.5g}  M={row.m_gev:.3e} GeV  "
            f"mu={row.mu_ev:.3e} eV  Delta_FT={g3.delta_ft:.3e}  [{g3.status}]"
        )
    lines.append("")

    lines.append("[2] Architecture 1: Scale-Invariant Higgs-Dilaton")
    for xi_val in (xi, 1.0e-5):
        hd = higgs_dilaton_audit(xi_val)
        g3 = evaluate_g3_status(hd)
        lines.append(
            f"  xi={hd.xi:.3e}  beta_dil={hd.beta_dil:.4e}  "
            f"|gamma-1|={hd.abs_gamma_ppn_minus_1:.4e}  [{g3.status}]"
        )
    lines.append("")

    lines.append("[3] Architecture 4: Shift-Symmetric pNGB + Disformal Coupling")
    pngb = pngb_disformal_audit(
        f_a_ev=MPL_REDUCED_EV,
        m_dis_ev=1.0e12,  # 1 TeV
        lambda_de_ev=2.24e-3,
        chi_dot_ev2=5.0e-6,
    )
    g3_pngb = evaluate_g3_status(pngb)
    lines.append(
        f"  f_a={pngb.f_a_ev:.3e} eV  M_dis={pngb.m_dis_ev / GEV_TO_EV:.1f} GeV  "
        f"Delta={pngb.lorentzian_delta:.6f}  m_chi={pngb.m_chi_ev:.3e} eV  [{g3_pngb.status}, derivative-only symmetry assumed]"
    )
    lines.append("")

    lines.append("[4] Two-Field Clock-Switch Cross-Loop Bound")
    cs = clock_switch_cross_loop_audit(
        m_chi_ev=1.0e-33,
        m_phi_ev=1.0e7,  # 10 MeV
        chi_c_ev=1.0e-3 * MPL_REDUCED_EV,
        kappa_over_ahigh=1.0,
    )
    g3_cs = evaluate_g3_status(cs)
    lines.append(
        f"  Delta_FT^(chi-phi)={g3_cs.delta_ft:.3e}  "
        f"m_phi,max={cs.m_phi_max_natural_ev / MEV_TO_EV:.3e} MeV  "
        f"mass_ceiling_above_reference={cs.passes_trh_bound}  [{g3_cs.status}]"
    )
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Run GHRT Gate G3 radiative stability and EFT audits."
    )
    parser.add_argument(
        "--conjunto",
        type=Path,
        default=DEFAULT_CONJUNTO_CSV,
        help="Path to conjunto.csv sweep file.",
    )
    parser.add_argument(
        "--xi",
        type=float,
        default=HIGGS_DILATON_XI_PASS_MAX,
        help="Higgs-dilaton non-minimal coupling xi to audit.",
    )
    args = parser.parse_args(argv)
    print(_format_report(args.conjunto, args.xi))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
