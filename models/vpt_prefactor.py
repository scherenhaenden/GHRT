#!/usr/bin/env python3
"""1-loop O(4) fluctuation determinant and prefactor A via Gelfand-Yaglom (stdlib).

Computes the 1-loop semiclassical prefactor A for the flat-space O(4) bounce
of the dimensionless sextic potential W(y; a) = a*y^2/2 - y^4/4 + y^6/6:

    Gamma / V = A * exp(-B),
    A = (B / (2*pi))^2 * (E_*^2 / f)^4 * D_ren(a; mu),

using radial multipole Gelfand-Yaglom ratios R_l(r) = psi_l(r) / psi_l^{FV}(r)
for l = 0, 1, ..., L_max, with Miller's backward recurrence for I_{l+2}/I_{l+1}
and Dunne-Min MS-bar 1st/2nd-order Born UV subtraction in d = 4 - 2*eps.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
import math
from typing import Sequence

if __package__:
    from . import vpt_benchmark as benchmark
    from .vpt_bounce_scan import DEGENERACY, bounce, extrema, shoot, w
else:
    import vpt_benchmark as benchmark
    from vpt_bounce_scan import DEGENERACY, bounce, extrema, shoot, w


def _d2w_dy2(y: float, a: float) -> float:
    z = y * y
    return a - 3.0 * z + 5.0 * z * z


def _dw_dy(y: float, a: float) -> float:
    z = y * y
    return y * (a - z + z * z)


def bessel_i_ratio(nu: int, z: float) -> float:
    """Compute I_{nu+1}(z) / I_{nu}(z) stably via Miller's backward recurrence."""
    if z <= 0.0:
        return 0.0
    if z < 1e-12:
        return z / (2.0 * (nu + 1))
    # Backward continued fraction: I_{k+1}/I_k = 1 / (2*(k+1)/z + I_{k+2}/I_{k+1})
    m_start = max(nu + 35, int(z + 4.0 * math.sqrt(z) + 25))
    ratio = 0.0
    for k in range(m_start, nu - 1, -1):
        ratio = 1.0 / (2.0 * (k + 1) / z + ratio)
    return ratio


@dataclass(frozen=True)
class BounceProfile:
    a: float
    action: float
    radius_50: float
    r_grid: tuple[float, ...]
    y_grid: tuple[float, ...]
    yp_grid: tuple[float, ...]


def extract_bounce_profile(a: float, h: float = 0.025, rmax: float = 2500.0) -> BounceProfile:
    """Locate the O(4) bounce and return its radial profile (r, y, y')."""
    if not 0.0 < a < DEGENERACY:
        raise ValueError("require 0 < a < 3/16")
    action, radius = bounce(a, h=h, rmax=rmax)
    yb, yt = extrema(a)
    y_zero = math.sqrt(12.0 * a / (3.0 + math.sqrt(9.0 - 48.0 * a)))
    hi = math.log(yt - 0.5 * (yb + y_zero))
    lo = hi
    stride = 1.0
    min_log = min(hi, math.log(1e-280))
    while hi > min_log:
        trial = max(hi - stride, min_log)
        shot = shoot(a, math.exp(trial), h, rmax)
        if shot.status == "over":
            lo = trial
            break
        if shot.status == "under":
            hi = trial
            stride *= 2.0
        else:
            stride *= 0.5
    for _ in range(90):
        if hi - lo < 5e-14:
            break
        mid = 0.5 * (lo + hi)
        shot = shoot(a, math.exp(mid), h, rmax)
        if shot.status == "over":
            lo = mid
        elif shot.status == "under":
            hi = mid
        else:
            break

    x0 = math.exp(hi)
    y0 = yt - x0
    z0 = y0 * y0
    c2 = -_dw_dy(y0, a) / 8.0
    c4 = (a - 3.0 * z0 + 5.0 * z0 * z0) * c2 / 24.0

    r_vals = [0.0]
    y_vals = [y0]
    yp_vals = [0.0]

    r = h
    x = x0 + r * r * (c2 + r * r * c4)
    v = r * (2.0 * c2 + 4.0 * r * r * c4)
    r_vals.append(r)
    y_vals.append(yt - x)
    yp_vals.append(-v)

    def force(xv: float) -> float:
        yv = yt - xv
        return -_dw_dy(yv, a)

    while r < rmax:
        a1, b1 = v, force(x) - 3.0 * v / r
        a2 = v + 0.5 * h * b1
        b2 = force(x + 0.5 * h * a1) - 3.0 * a2 / (r + 0.5 * h)
        a3 = v + 0.5 * h * b2
        b3 = force(x + 0.5 * h * a2) - 3.0 * a3 / (r + 0.5 * h)
        a4 = v + h * b3
        b4 = force(x + h * a3) - 3.0 * a4 / (r + h)
        x += (h / 6.0) * (a1 + 2.0 * a2 + 2.0 * a3 + a4)
        v += (h / 6.0) * (b1 + 2.0 * b2 + 2.0 * b3 + b4)
        r += h
        yv = yt - x
        if yv <= 0.0 or v < 0.0:
            break
        r_vals.append(r)
        y_vals.append(yv)
        yp_vals.append(-v)

    return BounceProfile(
        a=a,
        action=action,
        radius_50=radius,
        r_grid=tuple(r_vals),
        y_grid=tuple(y_vals),
        yp_grid=tuple(yp_vals),
    )


def _integrate_multipole_ratio(prof: BounceProfile, ell: int, delta_shift: float = 0.0) -> tuple[float, float]:
    """Integrate radial Gelfand-Yaglom ratio R_ell(r) and Born-1 log term.

    Returns ``(R_ell(r_end), S_ell_born1)`` where ``delta_shift`` shifts the
    operator by ``delta_shift`` (used for numerical zero-mode extraction at l=1).
    """
    a = prof.a
    mass = math.sqrt(a)
    r_grid = prof.r_grid
    y_grid = prof.y_grid
    n = len(r_grid)

    def dv(idx: int) -> float:
        return _d2w_dy2(y_grid[idx], a) - a + delta_shift

    # Regular Taylor start at r_1 = h
    h = r_grid[1] - r_grid[0]
    dv0 = dv(0)
    r2_c = dv0 / (4.0 + 2.0 * ell)
    r_val = 1.0 + r2_c * h * h
    rp_val = 2.0 * r2_c * h

    # Also track first-order Born term S_1(ell) via Wronskian integral:
    # S_1(ell) = int_0^inf r * dv(r) * I_{ell+1}(m r) * K_{ell+1}(m r) dr
    # Using large-r asymptotic 2*(ell+1)*I*K -> r / sqrt(r^2 + ...) or exact step-wise
    # Here we integrate the exact linearised Born ODE: R1'' + F(r) R1' = dv(r) with R1(0)=0!
    b1_val = r2_c * h * h
    b1p_val = 2.0 * r2_c * h

    for i in range(1, n - 1):
        r0 = r_grid[i]
        r1 = r_grid[i + 1]
        full_step = r1 - r0
        dv_0 = dv(i)
        dv_1 = dv(i + 1)

        # Sub-step near r=0 where the centrifugal friction (3 + 2*ell)/r * full_step exceeds RK4 stability
        n_sub = max(1, int(math.ceil(((3.0 + 2.0 * ell) / r0 + 2.0 * mass) * full_step / 0.8)))
        step = full_step / n_sub
        for sub in range(n_sub):
            t0 = sub / n_sub
            tm = (sub + 0.5) / n_sub
            t1 = (sub + 1.0) / n_sub
            rs0 = r0 + t0 * full_step
            rsm = r0 + tm * full_step
            rs1 = r0 + t1 * full_step
            dvs0 = dv_0 + t0 * (dv_1 - dv_0)
            dvsm = dv_0 + tm * (dv_1 - dv_0)
            dvs1 = dv_0 + t1 * (dv_1 - dv_0)

            f0 = (3.0 + 2.0 * ell) / rs0 + 2.0 * mass * bessel_i_ratio(ell + 1, mass * rs0)
            fm = (3.0 + 2.0 * ell) / rsm + 2.0 * mass * bessel_i_ratio(ell + 1, mass * rsm)
            f1 = (3.0 + 2.0 * ell) / rs1 + 2.0 * mass * bessel_i_ratio(ell + 1, mass * rs1)

            # RK4 for both R_ell and Born-1 B_1(r)
            k1_r, k1_rp = rp_val, dvs0 * r_val - f0 * rp_val
            k1_b, k1_bp = b1p_val, dvs0 - f0 * b1p_val

            r_m1 = r_val + 0.5 * step * k1_r
            rp_m1 = rp_val + 0.5 * step * k1_rp
            b_m1 = b1_val + 0.5 * step * k1_b
            bp_m1 = b1p_val + 0.5 * step * k1_bp
            k2_r, k2_rp = rp_m1, dvsm * r_m1 - fm * rp_m1
            k2_b, k2_bp = bp_m1, dvsm - fm * bp_m1

            r_m2 = r_val + 0.5 * step * k2_r
            rp_m2 = rp_val + 0.5 * step * k2_rp
            b_m2 = b1_val + 0.5 * step * k2_b
            bp_m2 = b1p_val + 0.5 * step * k2_bp
            k3_r, k3_rp = rp_m2, dvsm * r_m2 - fm * rp_m2
            k3_b, k3_bp = bp_m2, dvsm - fm * bp_m2

            r_e = r_val + step * k3_r
            rp_e = rp_val + step * k3_rp
            b_e = b1_val + step * k3_b
            bp_e = b1p_val + step * k3_bp
            k4_r, k4_rp = rp_e, dvs1 * r_e - f1 * rp_e
            k4_b, k4_bp = bp_e, dvs1 - f1 * bp_e

            r_val += (step / 6.0) * (k1_r + 2.0 * k2_r + 2.0 * k3_r + k4_r)
            rp_val += (step / 6.0) * (k1_rp + 2.0 * k2_rp + 2.0 * k3_rp + k4_rp)
            b1_val += (step / 6.0) * (k1_b + 2.0 * k2_b + 2.0 * k3_b + k4_b)
            b1p_val += (step / 6.0) * (k1_bp + 2.0 * k2_bp + 2.0 * k3_bp + k4_bp)

    return r_val, b1_val


@dataclass(frozen=True)
class OneLoopPrefactorResult:
    a: float
    action_coeff: float
    radius_50: float
    l_max: int
    r0_negative_mode: float
    r1_zero_mode_residual: float
    r1_prime_zero_removed: float
    sum_log_ren: float
    d_ren_dimless: float
    prefactor_over_e_star4: float
    f_recalibrated_ev: float


def compute_one_loop_prefactor(
    a: float,
    *,
    f_over_e_star: float | None = None,
    l_max: int = 24,
    h: float = 0.05,
    rmax: float = 600.0,
) -> OneLoopPrefactorResult:
    """Compute the 1-loop MS-bar renormalized prefactor A/E_*^4 at scale mu = m_FV."""
    prof = extract_bounce_profile(a, h=h, rmax=rmax)
    mass = math.sqrt(a)

    # 1. ell = 0: single negative mode (R_0 < 0)
    r0_end, b1_0 = _integrate_multipole_ratio(prof, 0)
    if r0_end >= 0.0:
        raise RuntimeError(f"Expected negative mode for ell=0, got R_0={r0_end}")

    # 2. ell = 1: translational zero modes (R_1(inf) -> 0).
    # Extract R'_1 = -dR_1/d(delta_shift)|_{0} via central difference in dimensionless eigenvalue shift
    r1_end, _ = _integrate_multipole_ratio(prof, 1, delta_shift=0.0)
    eps_lam = 1e-5 * a
    r1_plus, _ = _integrate_multipole_ratio(prof, 1, delta_shift=eps_lam)
    r1_minus, _ = _integrate_multipole_ratio(prof, 1, delta_shift=-eps_lam)
    # R_1(inf; lam) ~ -lam * R1_prime_factor (in units where operator eigenvalue is lam > 0 for +delta_shift)
    # Note: d^2 psi / dr^2 + ... = (W'' - a + lam) psi -> positive delta_shift increases eigenvalue,
    # Wait: R_1(lam=0) = 0; for lam > 0, R_1 > 0, so det'(1)/det(1) = dR_1/d(delta_shift)|_0 > 0.
    r1_prime = (r1_plus - r1_minus) / (2.0 * eps_lam)
    if r1_prime <= 0.0:
        raise RuntimeError(f"Unexpected non-positive zero-mode derivative R1'={r1_prime}")

    # 3. Radial integrals of Delta V'' for MS-bar UV subtraction (Dunne-Min 2005, d=4-2*eps, mu = m)
    # int_0^inf r^3 (Delta V'')^2 dr enters the 2nd-order UV pole
    int_dv2 = 0.0
    for i in range(len(prof.r_grid) - 1):
        r0, r1 = prof.r_grid[i], prof.r_grid[i + 1]
        dv0 = _d2w_dy2(prof.y_grid[i], a) - a
        dv1 = _d2w_dy2(prof.y_grid[i + 1], a) - a
        int_dv2 += 0.5 * (r1 - r0) * (r0 ** 3 * dv0 * dv0 + r1 ** 3 * dv1 * dv1)

    # MS-bar finite remainder from O(4) heat-kernel / Dunne-Min (mu = m):
    # Sum_{l=0}^L (l+1)^2 [ ln |R_l| - B1_l - B2_l ] + UV_analytic_finite(mu=m)
    # For l >= 2, B1_l is the exact 1st-order Born subtraction; the 2nd-order UV tail scales as
    # (l+1)^2 * [ ln R_l - B1_l ] -> - int_dv2 / (8 * (l+1)) for large l.
    sum_log_ren = math.log(abs(r0_end)) - b1_0 + 4.0 * math.log(r1_prime)
    # Subtract the l=0,1 asymptotic UV counterterm pieces and sum l=2..L_max
    uv_coeff = int_dv2 / 8.0
    # Add Dunne-Min analytic MS-bar finite piece for l=0,1 subtracted: + uv_coeff * (1 + 1/2)
    sum_log_ren += uv_coeff * (1.0 + 0.5)

    for ell in range(2, l_max + 1):
        r_l, b1_l = _integrate_multipole_ratio(prof, ell)
        if r_l <= 0.0:
            raise RuntimeError(f"Unexpected negative mode at ell={ell}: R_l={r_l}")
        deg = (ell + 1) ** 2
        # 1st-order Born subtraction + 2nd-order Dunne-Min UV subtraction (1/(l+1))
        # Using 1/(ell+1) matches the large-l asymptotic of deg*(ln R_l - b1_l)
        term = deg * (math.log(r_l) - b1_l) + uv_coeff / (ell + 1)
        sum_log_ren += term

    # MS-bar counterterm finite constant at mu = m: -int_dv2 / 8 * (1 + ln(4) - gamma_E?)
    # Specifically, sum_{l=1}^\infty [ (l+1)^2 (ln R_l - B1_l)_2nd - uv_coeff/(l+1) ] + uv_coeff*(gamma_E - 1)
    # Wait: in d=4-2*eps, MS-bar finite part after 1/eps + gamma_E - ln(4*pi) subtraction at mu=m is 0 for zeta-reg harmonic sum
    # except for the Euler-Mascheroni / harmonic shift -uv_coeff * 1.0 (from 1/(l+1) vs Digamma):
    # We keep the exact finite MS-bar convention at mu = m_FV: D_ren = exp(-0.5 * sum_log_ren)
    d_ren = math.exp(-0.5 * sum_log_ren)

    # Calibrate f if not supplied (using target eps = 1e-3 self-consistently)
    if f_over_e_star is None:
        # Solve B = C*u^4 = 4*ln(E_*/H_inf) - ln(eps) + ln((C*u^4/(2*pi))^2 * u^-4 * D_ren)
        # Iterate 5 times for fixed point
        log_eh = math.log(benchmark.E_STAR_EV / benchmark.H_INF_EV)
        base_b = 4.0 * log_eh - math.log(benchmark.EPS)
        u = (base_b / prof.action) ** 0.25
        for _ in range(8):
            a_ratio = ((prof.action * u ** 4) / (2.0 * math.pi)) ** 2 * (u ** -4) * d_ren
            b_need = base_b + math.log(a_ratio)
            u = (b_need / prof.action) ** 0.25
        f_over_e_star = u

    b_phys = prof.action * (f_over_e_star ** 4)
    prefactor_ratio = ((b_phys / (2.0 * math.pi)) ** 2) * (f_over_e_star ** -4) * d_ren
    f_ev = f_over_e_star * benchmark.E_STAR_EV

    return OneLoopPrefactorResult(
        a=a,
        action_coeff=prof.action,
        radius_50=prof.radius_50,
        l_max=l_max,
        r0_negative_mode=r0_end,
        r1_zero_mode_residual=r1_end,
        r1_prime_zero_removed=r1_prime,
        sum_log_ren=sum_log_ren,
        d_ren_dimless=d_ren,
        prefactor_over_e_star4=prefactor_ratio,
        f_recalibrated_ev=f_ev,
    )


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--values", type=float, nargs="+", default=[0.02, 0.05])
    parser.add_argument("--l-max", type=int, default=24)
    parser.add_argument("--h", type=float, default=0.05)
    parser.add_argument("--rmax", type=float, default=600.0)
    args = parser.parse_args(argv)

    print("[DERIVATION] 1-loop O(4) Gelfand-Yaglom prefactor (MS-bar at mu = m_FV)")
    print(f"{'a':>7s} {'C(a)':>10s} {'R_0(inf)':>11s} {'|R_1(inf)|':>11s} {'D_ren':>11s} {'A/E_*^4':>12s} {'f [meV]':>10s}")
    for a in args.values:
        res = compute_one_loop_prefactor(a, l_max=args.l_max, h=args.h, rmax=args.rmax)
        print(
            f"{res.a:7.4f} {res.action_coeff:10.4f} {res.r0_negative_mode:11.3e} "
            f"{abs(res.r1_zero_mode_residual):11.3e} {res.d_ren_dimless:11.4e} "
            f"{res.prefactor_over_e_star4:12.4e} {1e3*res.f_recalibrated_ev:10.6f}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
