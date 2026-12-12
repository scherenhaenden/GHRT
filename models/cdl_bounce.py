#!/usr/bin/env python3
"""Gravitational O(4) Coleman-De Luccia bounce solver and 2-field Hessian diagnostic.

Solves the 1-field gravitational O(4) CDL bounce from a Minkowski false vacuum
(V_F = 0 -> V_T < 0 AdS) for the dimensionless sextic potential
W(y; a) = a*y^2/2 - y^4/4 + y^6/6 using RK4 shooting with regular pole series
at xi_hat = h and a boundary-matched action difference free of 1/eps_g
catastrophic cancellation.

Also provides Hawking-Moss (V_F > 0) action and S^4 negative-mode counting,
plus the 2-field (chi, phi) Hessian mixing diagnostic from docs/23 §B.
Note: the coupled gravitational fluctuation spectrum and determinant
remain open.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
import math


DEGENERACY = 3.0 / 16.0
SIGMA_DEG = 9.0 / (64.0 * math.sqrt(3.0))
OPEN_LIMITATION_NOTE = (
    "Note: 1-field CDL and Hawking-Moss/2-field local Hessian diagnostics are "
    "implemented. The physical negative modes and determinant for the nonconstant "
    "gravitational branch remain open."
)


def w(y: float, a: float) -> float:
    """Dimensionless sextic potential W(y; a) = a*y^2/2 - y^4/4 + y^6/6."""
    z = y * y
    return z * (a / 2.0 + z * (-0.25 + z / 6.0))


def dw_dy(y: float, a: float) -> float:
    """First derivative W'(y; a) = a*y - y^3 + y^5."""
    z = y * y
    return y * (a + z * (-1.0 + z))


def d2w_dy2(y: float, a: float) -> float:
    """Second derivative W''(y; a) = a - 3*y^2 + 5*y^4."""
    z = y * y
    return a + z * (-3.0 + 5.0 * z)


def extrema(a: float) -> tuple[float, float]:
    """Return (y_barrier, y_true) for 0 < a < 1/4."""
    d = math.sqrt(1.0 - 4.0 * a)
    yb = math.sqrt(2.0 * a / (1.0 + d))
    yt = math.sqrt((1.0 + d) / 2.0)
    return yb, yt


def delta_w(a: float) -> float:
    """Return Delta W = W(0; a) - W(y_true; a) > 0 for 0 < a < 3/16."""
    _, yt = extrema(a)
    z = yt * yt
    return z * z * (DEGENERACY - a) / (3.0 * (z - 0.25))


def thin_wall_flat_action(a: float) -> float:
    """Flat-space thin-wall bounce action B_TW/(f/E*)^4."""
    delta = delta_w(a)
    return 27.0 * math.pi**2 * SIGMA_DEG**4 / (2.0 * delta**3)


def thin_wall_quench_eps(a: float) -> float:
    """Thin-wall gravitational quenching parameter eps_{g,quench}^{TW}.

    In CDL thin-wall AdS decay, the Israel junction condition gives
    rho_0 = 3*S_1 / (Delta V * (1 - 3*S_1^2 / (4 * M_Pl^2 * Delta V))).
    With eps_g = f^2 / (3 * M_Pl^2), S_1 = sigma * f^2 * E_*, and
    Delta V = Delta W * f^2 * E_*^2, the quenching ratio is
    3*S_1^2 / (4 * M_Pl^2 * Delta V) = (9 * sigma^2 / (4 * Delta W)) * eps_g,
    so eps_{g,quench}^{TW} = 4 * Delta W / (9 * sigma_deg^2).
    """
    return 4.0 * delta_w(a) / (9.0 * SIGMA_DEG**2)


def thin_wall_cdl_action(a: float, eps_g: float) -> float:
    """CDL thin-wall gravitational action B_TW_CDL/(f/E*)^4."""
    eps_q = thin_wall_quench_eps(a)
    if eps_g >= eps_q:
        return math.inf
    return thin_wall_flat_action(a) / (1.0 - eps_g / eps_q) ** 2


@dataclass(frozen=True)
class CDLTrajectory:
    status: str
    action: float
    kinetic: float
    potential: float
    grav_term: float
    radius: float
    end_r: float
    end_y: float
    end_b: float
    end_bp: float
    max_constraint_residual: float


@dataclass(frozen=True)
class CDLBounceResult:
    a: float
    eps_g: float
    action: float
    radius: float
    end_r: float
    end_y: float
    end_b: float
    end_bp: float
    max_constraint_residual: float
    b_tw_flat: float
    eps_g_quench_tw: float
    b_tw_cdl: float


def _constraint_residual(y: float, v: float, b: float, bp: float, a: float, eps_g: float) -> float:
    """Euclidean Friedmann constraint residual |b'^2 - 1 - eps_g*b^2*(y'^2/2 - W)|."""
    return abs(bp * bp - 1.0 - eps_g * b * b * (0.5 * v * v - w(y, a)))


def shoot_cdl(a: float, eps_g: float, x0: float, h: float = 0.025, rmax: float = 2500.0,
              *, profile: list[tuple[float, float]] | None = None) -> CDLTrajectory:
    """Integrate O(4) gravitational CDL equations with x = y_t - y and RK4."""
    yb, yt = extrema(a)
    zb = yb * yb

    def force(x: float) -> float:
        y = yt - x
        return x * y * (y * y - zb) * (2.0 * yt - x)

    def derivs(x: float, v: float, b: float, bp: float) -> tuple[float, float, float, float]:
        y = yt - x
        dx = v
        dv = force(x) - 3.0 * (bp / b) * v
        db = bp
        dbp = -eps_g * b * (v * v + w(y, a))
        return dx, dv, db, dbp

    y0 = yt - x0
    w0 = w(y0, a)
    wpp0 = d2w_dy2(y0, a)

    # Regular pole series at xi_hat = h:
    # x = x0 + c2*r^2 + c4*r^4, b = r + b3*r^3 + b5*r^5
    b3 = -eps_g * w0 / 6.0
    c2 = force(x0) / 8.0
    c4 = (wpp0 + 2.0 * eps_g * w0) * c2 / 24.0
    b5 = -eps_g * (b3 * w0 + 12.0 * c2 * c2) / 20.0

    r = h
    r2 = r * r
    r4 = r2 * r2
    x = x0 + r2 * (c2 + r2 * c4)
    v = r * (2.0 * c2 + 4.0 * r2 * c4)
    b = r * (1.0 + r2 * (b3 + r2 * b5))
    bp = 1.0 + r2 * (3.0 * b3 + 5.0 * r2 * b5)

    # Pole-series quadrature on [0, h]
    kinetic = math.pi**2 * (2.0 * c2 * c2 / 3.0) * r**6
    potential = math.pi**2 * (0.5 * w0 * r**4 + (b3 * w0 + 8.0 * c2 * c2 / 3.0) * r**6)
    grav_term = -math.pi**2 * (eps_g * w0 * w0 / 12.0) * r**6

    y = yt - x
    if profile is not None:
        profile[:] = [(0.0, y0), (r, y)]
    max_res = _constraint_residual(y, v, b, bp, a, eps_g)
    radius = math.nan
    target = 0.5 * yt

    def integrand_terms(cur_y: float, cur_v: float, cur_b: float, cur_bp: float) -> tuple[float, float, float]:
        wy = w(cur_y, a)
        b3_cur = cur_b * cur_b * cur_b
        kin = 0.5 * b3_cur * cur_v * cur_v
        pot = b3_cur * wy
        diff = wy - 0.5 * cur_v * cur_v
        denom = 1.0 + cur_bp
        grav = -eps_g * (b3_cur * cur_b * cur_b) * (diff * diff) / (denom * denom)
        return kin, pot, grav

    old_kin, old_pot, old_grav = integrand_terms(y, v, b, bp)

    while r < rmax:
        old_r = r
        old_y = y
        step = min(h, rmax - r)
        half = 0.5 * step

        k1 = derivs(x, v, b, bp)
        k2 = derivs(x + half * k1[0], v + half * k1[1], b + half * k1[2], bp + half * k1[3])
        k3 = derivs(x + half * k2[0], v + half * k2[1], b + half * k2[2], bp + half * k2[3])
        k4 = derivs(x + step * k3[0], v + step * k3[1], b + step * k3[2], bp + step * k3[3])

        x += step * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0]) / 6.0
        v += step * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1]) / 6.0
        b += step * (k1[2] + 2.0 * k2[2] + 2.0 * k3[2] + k4[2]) / 6.0
        bp += step * (k1[3] + 2.0 * k2[3] + 2.0 * k3[3] + k4[3]) / 6.0
        r += step
        y = yt - x

        if not (math.isfinite(y) and math.isfinite(v) and math.isfinite(b) and math.isfinite(bp)):
            return CDLTrajectory("unstable", math.nan, math.nan, math.nan, math.nan, radius, r, y, b, bp, max_res)
        if abs(y) > 1e4 or b <= 0.0 or 1.0 + bp <= 1e-12:
            return CDLTrajectory("unstable", math.nan, math.nan, math.nan, math.nan, radius, r, y, b, bp, max_res)
        if r == old_r:
            raise RuntimeError("step too small to advance the radial coordinate")

        if profile is not None:
            profile.append((r, y))
        res = _constraint_residual(y, v, b, bp, a, eps_g)
        if res > max_res:
            max_res = res

        cur_kin, cur_pot, cur_grav = integrand_terms(y, v, b, bp)
        kinetic += math.pi**2 * step * (old_kin + cur_kin)
        potential += math.pi**2 * step * (old_pot + cur_pot)
        grav_term += math.pi**2 * step * (old_grav + cur_grav)
        old_kin, old_pot, old_grav = cur_kin, cur_pot, cur_grav

        if math.isnan(radius) and old_y >= target and y < target:
            radius = old_r + step * (old_y - target) / (old_y - y)
        if y <= 0.0:
            action = kinetic + potential + grav_term
            return CDLTrajectory("over", action, kinetic, potential, grav_term, radius, r, y, b, bp, max_res)
        if v < 0.0:
            action = kinetic + potential + grav_term
            return CDLTrajectory("under", action, kinetic, potential, grav_term, radius, r, y, b, bp, max_res)

    action = kinetic + potential + grav_term
    return CDLTrajectory("truncated", action, kinetic, potential, grav_term, radius, r, y, b, bp, max_res)


def cdl_bounce(a: float, eps_g: float = 0.0, h: float = 0.025, rmax: float = 2500.0,
               *, profile: list[tuple[float, float]] | None = None) -> CDLBounceResult:
    """Find the O(4) gravitational CDL bounce action B_CDL/(f/E*)^4 and radius R50."""
    if not 0.0 < a < DEGENERACY:
        raise ValueError("require 0 < a < 3/16")
    if eps_g < 0.0 or not math.isfinite(eps_g):
        raise ValueError("require finite eps_g >= 0")
    if not (math.isfinite(h) and math.isfinite(rmax) and 0.0 < h < rmax):
        raise ValueError("require finite radii with 0 < h < rmax")

    yb, yt = extrema(a)
    y_zero = math.sqrt(12.0 * a / (3.0 + math.sqrt(9.0 - 48.0 * a)))
    hi = math.log(yt - 0.5 * (yb + y_zero))
    under = shoot_cdl(a, eps_g, math.exp(hi), h, rmax)
    if under.status != "under":
        raise RuntimeError(f"initial undershoot unresolved ({under.status}); check step and rmax")

    min_log_offset = min(hi, math.log(1e-280))
    stride = 1.0
    while hi > min_log_offset:
        trial = max(hi - stride, min_log_offset)
        shot = shoot_cdl(a, eps_g, math.exp(trial), h, rmax)
        if shot.status == "over":
            lo = trial
            break
        if shot.status == "unstable":
            raise RuntimeError("unstable trajectory; reduce step or check eps_g")
        if shot.status == "under":
            hi, under = trial, shot
            stride *= 2.0
        else:
            stride *= 0.5
            if stride < 1e-12:
                raise RuntimeError("no resolved overshoot before radial cutoff; increase rmax or eps_g may quench decay")
    else:
        raise RuntimeError("no overshoot in representable offset range; decay may be gravitationally quenched")

    for _ in range(100):
        if hi - lo < 5e-14:
            break
        for fraction in (0.5, 0.25, 0.75):
            trial = lo + fraction * (hi - lo)
            if not lo < trial < hi:
                continue
            shot = shoot_cdl(a, eps_g, math.exp(trial), h, rmax)
            if shot.status == "over":
                lo = trial
                break
            if shot.status == "under":
                hi, under = trial, shot
                break
            if shot.status == "unstable":
                raise RuntimeError("unstable trajectory; reduce step")
        else:
            break

    action = under.action
    if not math.isfinite(action) or action <= 0.0 or under.potential >= 0.0:
        raise RuntimeError("invalid CDL bounce action")

    mass = math.sqrt(a)
    tail_ratio = math.pi**2 * under.end_b**3 * mass * under.end_y**2 / action
    if not 0.0 < under.end_y < 1e-3 * mass or tail_ratio > 1e-5:
        raise RuntimeError(f"false-vacuum tail unresolved: estimated tail/action={tail_ratio:.3g}")

    if eps_g == 0.0:
        virial_error = abs(under.kinetic / (-2.0 * under.potential) - 1.0)
        if virial_error > 1e-5:
            raise RuntimeError(f"4D flat-space scaling check failed: relative residual={virial_error:.3g}")

    if profile is not None:
        # Reproduce the accepted shot in offset variables, even when yt - offset rounds to yt.
        shot = shoot_cdl(a, eps_g, math.exp(hi), h, rmax, profile=profile)
        if shot.status != "under" or shot.action != action:
            raise RuntimeError("Could not reproduce the validated shooting profile")
    return CDLBounceResult(
        a=a,
        eps_g=eps_g,
        action=action,
        radius=under.radius,
        end_r=under.end_r,
        end_y=under.end_y,
        end_b=under.end_b,
        end_bp=under.end_bp,
        max_constraint_residual=under.max_constraint_residual,
        b_tw_flat=thin_wall_flat_action(a),
        eps_g_quench_tw=thin_wall_quench_eps(a),
        b_tw_cdl=thin_wall_cdl_action(a, eps_g),
    )


@dataclass(frozen=True)
class Hessian2FieldResult:
    m_chi_sq: float
    m_phi_sq: float
    mu_sq: float
    trace: float
    determinant: float
    lambda_plus: float
    lambda_minus: float
    has_negative_mode: bool
    diagonal_positive_only: bool


def two_field_hessian(m_chi_sq: float, m_phi_sq: float, mu_sq: float) -> Hessian2FieldResult:
    """Evaluate eigenvalues of the 2x2 canonical Hessian [[m_chi^2, mu^2], [mu^2, m_phi^2]]."""
    trace = m_chi_sq + m_phi_sq
    det = m_chi_sq * m_phi_sq - mu_sq * mu_sq
    disc = math.sqrt((m_chi_sq - m_phi_sq) ** 2 + 4.0 * mu_sq * mu_sq)
    lam_plus = 0.5 * (trace + disc)
    lam_minus = 0.5 * (trace - disc)
    return Hessian2FieldResult(
        m_chi_sq=m_chi_sq,
        m_phi_sq=m_phi_sq,
        mu_sq=mu_sq,
        trace=trace,
        determinant=det,
        lambda_plus=lam_plus,
        lambda_minus=lam_minus,
        has_negative_mode=(lam_minus < 0.0),
        diagonal_positive_only=(m_chi_sq > 0.0 and m_phi_sq > 0.0),
    )


def s4_harmonic_degeneracy(ell: int) -> int:
    """Multiplicity of the ell-th scalar spherical harmonic on S^4."""
    if ell < 0:
        raise ValueError("ell must be non-negative")
    return (2 * ell + 3) * (ell + 2) * (ell + 1) // 6


@dataclass(frozen=True)
class HawkingMossResult:
    v_false: float
    v_barrier: float
    m_pl: float
    h_b_sq: float
    b_hm: float
    eigenvalues: tuple[float, ...]
    negative_branch_counts: tuple[int, ...]
    negative_mode_multiplicity: int
    note: str


def hawking_moss_diagnostic(
    v_false: float,
    v_barrier: float,
    m_pl: float,
    m_chi_sq: float,
    m_phi_sq: float,
    mu_sq: float,
) -> HawkingMossResult:
    """Compute Hawking-Moss action B_HM and count negative S^4 harmonic modes."""
    if v_false <= 0.0 or v_barrier <= v_false:
        raise ValueError("require 0 < V_F < V_B for de Sitter Hawking-Moss")
    if m_pl <= 0.0:
        raise ValueError("require M_Pl > 0")

    b_hm = 24.0 * math.pi**2 * (m_pl**4) * (1.0 / v_false - 1.0 / v_barrier)
    h_b_sq = v_barrier / (3.0 * m_pl * m_pl)

    if not math.isfinite(h_b_sq) or h_b_sq <= 0:
        raise ValueError("Require finite positive barrier curvature scale")
    hess = two_field_hessian(m_chi_sq, m_phi_sq, mu_sq)
    eigvals = (hess.lambda_plus, hess.lambda_minus)
    branch_counts: list[int] = []
    total_mult = 0
    for mu_i_sq in eigvals:
        if mu_i_sq >= 0.0:
            branch_counts.append(0)
            continue
        # Test ell*(ell+3) < |mu_i^2|/H^2 exactly for the supplied floats.
        # Avoid iterating through ~10^30 harmonics at the meV benchmark.
        mn, md = (-mu_i_sq).as_integer_ratio()
        hn, hd = h_b_sq.as_integer_ratio()
        largest = (mn * hd - 1) // (md * hn)
        count = (math.isqrt(9 + 4 * largest) - 3) // 2 + 1
        total_mult += count * (count + 1)**2 * (count + 2) // 12
        branch_counts.append(count)

    return HawkingMossResult(
        v_false=v_false,
        v_barrier=v_barrier,
        m_pl=m_pl,
        h_b_sq=h_b_sq,
        b_hm=b_hm,
        eigenvalues=eigvals,
        negative_branch_counts=tuple(branch_counts),
        negative_mode_multiplicity=total_mult,
        note=OPEN_LIMITATION_NOTE,
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--a", type=float, default=0.185, help="Dimensionless sextic parameter 0 < a < 3/16")
    parser.add_argument(
        "--eps-g",
        type=float,
        nargs="+",
        default=[0.0, 0.01, 0.03, 0.05],
        help="Dimensionless gravitational coupling(s) eps_g = f^2/(3 M_Pl^2)",
    )
    parser.add_argument("--step", type=float, default=0.025, help="RK4 radial step size")
    parser.add_argument("--rmax", type=float, default=2500.0, help="Maximum radial coordinate")
    args = parser.parse_args()

    print(f"# 1-field O(4) CDL bounce scan (a={args.a:.6f}, eps_g_quench_TW={thin_wall_quench_eps(args.a):.6g})")
    print("eps_g     R50        B_CDL/(f/E*)^4  B_CDL/B_flat  TW_CDL/TW_flat  max|C|")
    flat_res = cdl_bounce(args.a, 0.0, args.step, args.rmax)
    for eps in args.eps_g:
        res = flat_res if eps == 0.0 else cdl_bounce(args.a, eps, args.step, args.rmax)
        ratio = res.action / flat_res.action
        tw_ratio = res.b_tw_cdl / res.b_tw_flat
        print(
            f"{eps:7.4f}  {res.radius:9.4f}  {res.action:14.7g}  "
            f"{ratio:12.6f}  {tw_ratio:14.6f}  {res.max_constraint_residual:10.3e}"
        )

    print("\n# 2-field Hessian mixing diagnostic (docs/23 §B)")
    for params in ((1.0, 4.0, 1.0), (1.0, 4.0, 3.0)):
        h_res = two_field_hessian(*params)
        print(
            f"(m_chi^2, m_phi^2, mu^2)={params}: det={h_res.determinant:g}, "
            f"lambda+= {h_res.lambda_plus:.6g}, lambda-= {h_res.lambda_minus:.6g}, "
            f"unstable={h_res.has_negative_mode}"
        )

    hm = hawking_moss_diagnostic(v_false=1.0, v_barrier=2.0, m_pl=1.0, m_chi_sq=1.0, m_phi_sq=4.0, mu_sq=3.0)
    print(
        f"\n# Hawking-Moss diagnostic (V_F=1, V_B=2, M_Pl=1): B_HM={hm.b_hm:.6g}, "
        f"H_B^2={hm.h_b_sq:.6g}, neg_branches={hm.negative_branch_counts}, "
        f"neg_mode_mult={hm.negative_mode_multiplicity}"
    )
    print(OPEN_LIMITATION_NOTE)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
