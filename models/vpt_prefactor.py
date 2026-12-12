#!/usr/bin/env python3
"""1-loop O(4) fluctuation determinant and prefactor A via Gelfand-Yaglom (stdlib).

Computes the 1-loop semiclassical prefactor A for the flat-space O(4) bounce
of the dimensionless sextic potential W(y; a) = a*y^2/2 - y^4/4 + y^6/6:

    Gamma / V = A * exp(-B),
    A = (B / (2*pi))^2 * (E_*^2 / f)^4 * D_ren(a; mu),

using radial multipole Gelfand-Yaglom ratios R_l(r) = psi_l(r) / psi_l^{FV}(r)
for l = 0, 1, ..., L_max, with Miller's backward recurrence for I_{l+2}/I_{l+1}
and Dunne-Kirsten Eq. (1.10) for d = 4. See docs/27 for finite-cutoff limitations.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
import math
from typing import Sequence

if __package__:
    from . import vpt_benchmark as benchmark
    from .vpt_bounce_scan import DEGENERACY, bounce_with_offset, extrema
else:
    import vpt_benchmark as benchmark
    from vpt_bounce_scan import DEGENERACY, bounce_with_offset, extrema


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
    action, radius, x0 = bounce_with_offset(a, h=h, rmax=rmax)
    yb, yt = extrema(a)

    def force(xv: float) -> float:
        # Keep the factorized force used by the shot, including near the true vacuum.
        yv = yt - xv
        return xv * yv * (yv * yv - yb * yb) * (2 * yt - xv)

    y0 = yt - x0
    z0 = y0 * y0
    c2 = force(x0) / 8.0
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

    if y_vals[-1] > 1e-5 * math.sqrt(a) or not math.isfinite(y_vals[-1]):
        raise RuntimeError("Profile tail unresolved for fluctuation calculation")
    return BounceProfile(
        a=a,
        action=action,
        radius_50=radius,
        r_grid=tuple(r_vals),
        y_grid=tuple(y_vals),
        yp_grid=tuple(yp_vals),
    )


def _integrate_multipole_ratio(prof: BounceProfile, ell: int, delta_shift: float = 0.0) -> tuple[float, int]:
    """Shift both operators by lambda. Return the ratio and sampled radial node count."""
    mass2 = prof.a + delta_shift
    mass = math.sqrt(mass2)
    r_grid, y, yp = prof.r_grid, prof.y_grid, prof.yp_grid
    h = r_grid[1]
    y0 = y[0]
    v0 = _d2w_dy2(y0, prof.a) - prof.a
    v2 = (-6 * y0 + 20 * y0**3) * _dw_dy(y0, prof.a) / 8
    c2 = v0 / (4 * (ell + 2))
    c4 = (v2 + (v0 - 2 * mass2 / (ell + 2)) * c2) / (8 * (ell + 3))
    value = 1 + h**2 * (c2 + h**2 * c4)
    slope = h * (2 * c2 + 4 * h**2 * c4)
    nodes = 0

    def friction(r: float) -> float:
        return (3 + 2 * ell) / r + 2 * mass * bessel_i_ratio(ell + 1, mass * r)

    f0 = friction(h)
    dv0 = _d2w_dy2(y[1], prof.a) - prof.a
    for i in range(1, len(r_grid) - 1):
        r0, width = r_grid[i], r_grid[i + 1] - r_grid[i]
        # Cubic Hermite field interpolation prevents an O(h^2) error amplified by L^2.
        dy = y[i + 1] - y[i]
        b1 = width * yp[i]
        b2 = 3 * dy - 2 * b1 - width * yp[i + 1]
        b3 = b1 + width * yp[i + 1] - 2 * dy

        def potential(t: float) -> float:
            v = y[i] + t * (b1 + t * (b2 + t * b3))
            return v * v * (5 * v * v - 3)

        n_sub = max(1, math.ceil(((3 + 2 * ell) / r0 + 2 * mass) * width / 0.8))
        step = width / n_sub
        for j in range(n_sub):
            tm, t1 = (j + 0.5) / n_sub, (j + 1) / n_sub
            fm, f1 = friction(r0 + tm * width), friction(r0 + t1 * width)
            dvm, dv1 = potential(tm), potential(t1)
            k1, l1 = slope, dv0 * value - f0 * slope
            k2 = slope + 0.5 * step * l1
            l2 = dvm * (value + 0.5 * step * k1) - fm * k2
            k3 = slope + 0.5 * step * l2
            l3 = dvm * (value + 0.5 * step * k2) - fm * k3
            k4 = slope + step * l3
            l4 = dv1 * (value + step * k3) - f1 * k4
            old = value
            value += step / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            slope += step / 6 * (l1 + 2 * l2 + 2 * l3 + l4)
            nodes += (old < 0) != (value < 0)
            dv0, f0 = dv1, f1
    return value, nodes


def _counterterms(prof: BounceProfile, mu: float) -> tuple[float, float, float]:
    """Dunne & Kirsten (hep-th/0607066), Eq. (1.10), including the local finite term."""
    # The discarded last sample, if any, lies in the resolved exponential tail.
    end = 2 * ((len(prof.r_grid) - 1) // 2)
    sums = [[], [], []]
    for i in range(1, end + 1):
        r, y = prof.r_grid[i], prof.y_grid[i]
        v = y**2 * (5 * y**2 - 3)
        weight = 1 if i == end else (4 if i % 2 else 2)
        sums[0].append(weight * r * v / 2)
        local = weight * r**3 * v * (v + 2 * prof.a) / 8
        sums[1].append(local)
        sums[2].append(-local * (math.log(mu * r / 2) + 0.5772156649015329 + 1))
    first, second, finite = [math.fsum(t) * prof.r_grid[1] / 3 for t in sums]
    return first, second, finite


@dataclass(frozen=True)
class OneLoopPrefactorResult:
    a: float
    action_coeff: float
    radius_50: float
    l_max: int
    r0_nodes: int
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
    """Estimate the flat determinant at mu=m_FV with an explicit partial-wave cutoff."""
    if l_max < 2 or (f_over_e_star is not None and not 0 < f_over_e_star < math.inf):
        raise ValueError("Require l_max >= 2 and a finite positive f/E_*")
    prof = extract_bounce_profile(a, h=h, rmax=rmax)
    first, second, finite = _counterterms(prof, math.sqrt(a))
    r0_end, nodes = _integrate_multipole_ratio(prof, 0)
    if nodes != 1 or r0_end >= 0:
        raise RuntimeError(f"Unresolved radial negative mode: nodes={nodes}, R_0={r0_end}")
    r1_end, _ = _integrate_multipole_ratio(prof, 1)
    eps_lam = 1e-5 * a
    plus, _ = _integrate_multipole_ratio(prof, 1, eps_lam)
    minus, _ = _integrate_multipole_ratio(prof, 1, -eps_lam)
    r1_prime = (plus - minus) / (2 * eps_lam)
    if r1_prime <= 0 or abs(r1_end) > 1e-5:
        raise RuntimeError("Unresolved translational zero mode. Reduce the radial step.")
    # All waves, including ell=1 with the zero removed, get the same UV terms.
    logs = [math.log(abs(r0_end)), math.log(r1_prime)]
    for ell in range(2, l_max + 1):
        ratio, crossings = _integrate_multipole_ratio(prof, ell)
        if ratio <= 0 or crossings:
            raise RuntimeError(f"Unexpected node at ell={ell}")
        logs.append(math.log(ratio))
    sum_log_ren = finite + math.fsum(
        n**2 * log_ratio - n * first + second / n for n, log_ratio in enumerate(logs, 1)
    )
    d_ren = math.exp(-0.5 * sum_log_ren)

    # Calibrate f if not supplied (using target eps = 1e-3 self-consistently)
    if f_over_e_star is None:
        # Solve B = C*u^4 = 4*ln(E_*/H_inf) - ln(eps) + ln((C*u^4/(2*pi))^2 * u^-4 * D_ren)
        # Iterate 8 times for fixed point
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
        r0_nodes=nodes,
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

    print("[DERIVATION] 1-loop O(4) Gelfand-Yaglom prefactor (finite L, mu = m_FV)")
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
