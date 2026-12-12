#!/usr/bin/env python3
"""Compare thin-wall and numerical flat O(4) rate calibrations at a=0.180."""
import argparse
import math
from dataclasses import dataclass

if __package__:
    from . import vpt_benchmark as benchmark
    from .vpt_bounce_scan import bounce, thin_wall_action
else:
    import vpt_benchmark as benchmark
    from vpt_bounce_scan import bounce, thin_wall_action


SECONDS_PER_YEAR = 365.25 * 86400.0


def de_sitter_integral(x):
    """Integral of (1-exp(-s))^3 from 0 to x for zero initial bubble radius."""
    if not math.isfinite(x) or x < 0.0:
        raise ValueError("require finite H*(t-ti) >= 0")
    u = -math.expm1(-x)
    if x < 0.5:
        # x = -log(1-u). Summing from n=4 avoids cancellation at early times.
        return sum(u**n / n for n in range(4, 49))
    return x - u * (1.0 + u * (0.5 + u / 3.0))


@dataclass(frozen=True)
class RateCase:
    label: str
    f_ev: float
    action: float
    log_epsilon: float


def calibrate(target_epsilon=benchmark.EPS, prefactor_ratio=1.0, h=0.025, rmax=2500.0):
    """Fit f to epsilon at fixed a, E*, and H, with prefactor_ratio = A/E*^4."""
    if any(not math.isfinite(value) or value <= 0.0 for value in (target_epsilon, prefactor_ratio)):
        raise ValueError("require positive finite target epsilon and prefactor ratio")
    e_star = benchmark.E_STAR_EV
    log_prefactor = math.log(prefactor_ratio) + 4.0 * math.log(e_star / benchmark.H_INF_EV)
    target_action = log_prefactor - math.log(target_epsilon)
    if target_action <= 0.0:
        raise ValueError("target and prefactor must yield a positive bounce action")

    numerical, r50 = bounce(benchmark.A, h, rmax)
    thin_wall = thin_wall_action(benchmark.A)
    f_thin = e_star * (target_action / thin_wall)**0.25
    f_numerical = e_star * (target_action / numerical)**0.25
    fixed_f_action = numerical * (f_thin / e_star)**4
    cases = (
        RateCase("thin-wall calibrated", f_thin, target_action, math.log(target_epsilon)),
        RateCase("flat O(4), same f", f_thin, fixed_f_action, log_prefactor - fixed_f_action),
        RateCase("flat O(4), recalibrated", f_numerical, target_action, math.log(target_epsilon)),
    )
    return thin_wall, numerical, r50, cases


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--target-epsilon", type=float, default=benchmark.EPS)
    parser.add_argument("--prefactor-ratio", type=float, default=1.0, help="prefactor in units of E*^4")
    parser.add_argument("--time-years", type=float, default=1e14, help="time since the initial false-vacuum slice")
    parser.add_argument("--step", type=float, default=0.025)
    parser.add_argument("--rmax", type=float, default=2500.0)
    args = parser.parse_args()
    hubble = benchmark.H_INF_S
    try:
        # Multiply by H first to avoid overflowing the conversion to seconds.
        kernel = de_sitter_integral(hubble * args.time_years * SECONDS_PER_YEAR)
        tw, flat, r50, cases = calibrate(args.target_epsilon, args.prefactor_ratio, args.step, args.rmax)
    except (ValueError, RuntimeError) as exc:
        parser.error(str(exc))
    print(f"a={benchmark.A:.3f}, E*={1e3*benchmark.E_STAR_EV:.9g} meV, "
          f"H={hubble:.9g} s^-1, prefactor/E*^4={args.prefactor_ratio:.9g}")
    print(f"B_TW/(f/E*)^4={tw:.9g}, B_flat/(f/E*)^4={flat:.9g}, r50_flat={r50:.9g}")
    print(f"Constant-H de Sitter survival after {args.time_years:.9g} yr, wall speed c")
    print(f"{'case':24s} {'f [meV]':>10s} {'B':>12s} {'epsilon':>14s} "
          f"{'log10(eps)':>12s} {'Gamma [m^-3 s^-1]':>18s} {'1-P':>13s} {'P':>13s}")
    for case in cases:
        epsilon = math.exp(case.log_epsilon)
        gamma_si = epsilon * hubble**4 / benchmark.C**3
        exponent = (4.0 * math.pi / 3.0) * (epsilon * kernel)
        print(f"{case.label:24s} {1e3*case.f_ev:10.8f} {case.action:12.6f} {epsilon:14.7e} "
              f"{case.log_epsilon/math.log(10.0):12.6f} {gamma_si:18.7e} "
              f"{-math.expm1(-exponent):13.6e} {math.exp(-exponent):13.6e}")


if __name__ == "__main__":
    main()
