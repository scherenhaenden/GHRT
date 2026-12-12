#!/usr/bin/env python3
"""Flat O(4) GHRT-VPT bounce scan, dimensionless RK4 shooting (stdlib)."""
import argparse
import math
from typing import NamedTuple


DEGENERACY = 3.0 / 16.0
DEFAULT_VALUES = [0.02, 0.05, 0.10, 0.14, 0.16, 0.17, 0.18, 0.185]


def w(y, a):
    z = y * y
    return z * (a / 2.0 + z * (-1.0 / 4.0 + z / 6.0))


def extrema(a):
    d = math.sqrt(1.0 - 4.0 * a)
    return math.sqrt(2.0 * a / (1.0 + d)), math.sqrt((1.0 + d) / 2.0)


class Trajectory(NamedTuple):
    status: str
    kinetic: float
    potential: float
    radius: float
    end_r: float
    end_y: float


def shoot(a, x0, h, rmax):
    """Integrate x=yt-y and accumulate the dimensionless action terms."""
    yb, yt = extrema(a)
    zb = yb * yb

    def force(x):
        y = yt - x
        return x * y * (y * y - zb) * (2.0 * yt - x)

    def acceleration(x, v, r):
        return force(x) - 3.0 * v / r

    y0 = yt - x0
    z0 = y0 * y0
    # Regular center: x=x0+c2*r^2+c4*r^4, with F(x)=-W'(yt-x).
    c2 = force(x0) / 8.0
    c4 = (a - 3.0 * z0 + 5.0 * z0 * z0) * c2 / 24.0
    r = h
    x = x0 + r * r * (c2 + r * r * c4)
    v = r * (2.0 * c2 + 4.0 * r * r * c4)
    # Start the quadrature at the center using the series above.
    kinetic = math.pi**2 * (2.0 * c2 * c2 / 3.0) * r**6
    potential = math.pi**2 * (w(y0, a) * r**4 / 2.0 + 8.0 * c2 * c2 * r**6 / 3.0)
    radius = math.nan
    target = yt / 2.0
    while r < rmax:
        old_r, old_x, old_v = r, x, v
        old_y = yt - old_x
        step = min(h, rmax - r)
        a1, b1 = v, acceleration(x, v, r)
        a2 = v + step * b1 / 2.0
        b2 = acceleration(x + step * a1 / 2.0, a2, r + step / 2.0)
        a3 = v + step * b2 / 2.0
        b3 = acceleration(x + step * a2 / 2.0, a3, r + step / 2.0)
        a4 = v + step * b3
        b4 = acceleration(x + step * a3, a4, r + step)
        x += step * (a1 + 2.0 * a2 + 2.0 * a3 + a4) / 6.0
        v += step * (b1 + 2.0 * b2 + 2.0 * b3 + b4) / 6.0
        r += step
        y = yt - x
        if not (math.isfinite(y) and math.isfinite(v)) or abs(y) > 1e4:
            return Trajectory("unstable", math.nan, math.nan, radius, r, y)
        if r == old_r:
            raise RuntimeError("step too small to advance the radial coordinate")

        kinetic += math.pi**2 * step * (old_r**3 * old_v**2 + r**3 * v**2) / 2.0
        potential += math.pi**2 * step * (old_r**3 * w(old_y, a) + r**3 * w(y, a))
        if math.isnan(radius) and old_y >= target and y < target:
            radius = old_r + step * (old_y - target) / (old_y - y)
        if y <= 0.0:
            return Trajectory("over", kinetic, potential, radius, r, y)
        if v < 0.0:
            return Trajectory("under", kinetic, potential, radius, r, y)
    return Trajectory("truncated", kinetic, potential, radius, r, yt - x)


def bounce_with_offset(a, h=0.025, rmax=2500.0):
    """Return action coefficient, radius and the validated central offset yt-y(0)."""
    if not 0.0 < a < DEGENERACY:
        raise ValueError("require 0<a<3/16")
    if not (math.isfinite(h) and math.isfinite(rmax) and 0.0 < h < rmax):
        raise ValueError("require finite radii with 0<step<rmax")

    yb, yt = extrema(a)
    # Start between the barrier and the first zero of W. There W>0, so
    # the Euclidean mechanical energy starts below that of the false vacuum.
    y_zero = math.sqrt(12.0 * a / (3.0 + math.sqrt(9.0 - 48.0 * a)))
    hi = math.log(yt - (yb + y_zero) / 2.0)
    under = shoot(a, math.exp(hi), h, rmax)
    if under.status != "under":
        raise RuntimeError(f"initial undershoot unresolved ({under.status}); check step and rmax")

    # Move toward the true minimum in logarithmic steps. After a truncated
    # shot, shorten the stride without assigning a sign to the trial.
    min_log_offset = min(hi, math.log(1e-280))
    stride = 1.0
    while hi > min_log_offset:
        trial = max(hi - stride, min_log_offset)
        shot = shoot(a, math.exp(trial), h, rmax)
        if shot.status == "over":
            lo = trial
            break
        if shot.status == "unstable":
            raise RuntimeError("unstable trajectory; reduce step")
        if shot.status == "under":
            hi, under = trial, shot
            stride *= 2.0
        else:
            stride /= 2.0
            if stride < 1e-12:
                raise RuntimeError("no resolved overshoot before radial cutoff; increase rmax")
    else:
        raise RuntimeError("no overshoot in the representable offset range")

    # Midpoint is normally enough. If it is truncated, probe either side
    # while keeping both endpoints tied to resolved events.
    for _ in range(100):
        if hi - lo < 5e-14:
            break
        for fraction in (0.5, 0.25, 0.75):
            trial = lo + fraction * (hi - lo)
            if not lo < trial < hi:
                continue
            shot = shoot(a, math.exp(trial), h, rmax)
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

    action = under.kinetic + under.potential
    if not math.isfinite(action) or action <= 0.0 or under.potential >= 0.0:
        raise RuntimeError("invalid bounce action")
    mass = math.sqrt(a)
    tail_ratio = math.pi**2 * under.end_r**3 * mass * under.end_y**2 / action
    virial_error = abs(under.kinetic / (-2.0 * under.potential) - 1.0)
    # The turning point should be in the linear tail. The action estimate and
    # the four-dimensional scaling identity are separate numerical diagnostics.
    if not 0.0 < under.end_y < 1e-3 * mass or tail_ratio > 1e-6:
        raise RuntimeError(f"false-vacuum tail unresolved: estimated tail/action={tail_ratio:.3g}")
    if virial_error > 1e-5:
        raise RuntimeError(f"4D scaling check failed: relative residual={virial_error:.3g}")
    return action, under.radius, math.exp(hi)


def bounce(a, h=0.025, rmax=2500.0):
    """Return B/(f/E*)^4 and the dimensionless radius where y=yt/2."""
    action, radius, _ = bounce_with_offset(a, h, rmax)
    return action, radius


def thin_wall_action(a):
    _, yt = extrema(a)
    z = yt * yt
    delta = z * z * (DEGENERACY - a) / (3.0 * (z - 0.25))
    sigma = 9.0 / (64.0 * math.sqrt(3.0))
    return 27.0 * math.pi**2 * sigma**4 / (2.0 * delta**3)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--step", type=float, default=0.025)
    parser.add_argument("--rmax", type=float, default=2500.0)
    parser.add_argument("--values", type=float, nargs="+", default=DEFAULT_VALUES)
    args = parser.parse_args()
    if not (math.isfinite(args.step) and math.isfinite(args.rmax) and 0.0 < args.step < args.rmax):
        parser.error("require finite radii with 0<step<rmax")
    print("a       R50          B/(f/E*)^4    B_TW/(f/E*)^4  B/B_TW")
    exit_code = 0
    for a in args.values:
        try:
            action, radius = bounce(a, args.step, args.rmax)
            tw = thin_wall_action(a)
            radius_text = f"{radius:10.5g}" if math.isfinite(radius) else f"{'n/a':>10}"
            print(f"{a:.6f} {radius_text} {action:14.7g} {tw:16.7g} {action/tw:8.5f}")
        except (RuntimeError, ValueError) as exc:
            print(f"{a:.6f} unresolved: {exc}")
            exit_code = 1
    return exit_code


if __name__ == "__main__":
    raise SystemExit(main())
