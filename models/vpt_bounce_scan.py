#!/usr/bin/env python3
"""Flat O(4) GHRT-VPT bounce scan, dimensionless RK4 shooting (stdlib)."""
import argparse
import math


def w(y, a):
    z = y * y
    return a * z / 2.0 - z * z / 4.0 + z * z * z / 6.0


def extrema(a):
    d = math.sqrt(1.0 - 4.0 * a)
    return math.sqrt((1.0 - d) / 2.0), math.sqrt((1.0 + d) / 2.0)


def shoot(a, x0, h, rmax):
    """Integrate x=yt-y; return status, partial action, radius, and event data."""
    _, yt = extrema(a)
    zt = yt * yt
    zb = 1.0 - zt

    def acceleration(x, v, r):
        y = yt - x
        return x * y * (y * y - zb) * (2.0 * yt - x) - 3.0 * v / r

    force0 = x0 * yt * (zt - zb) * (2.0 * yt)
    r = h
    x, v = x0 + force0 * h * h / 8.0, force0 * h / 4.0
    action, radius = 0.0, math.nan
    target = yt / 2.0
    for _ in range(int(rmax / h)):
        oldr, oldx, oldv = r, x, v
        oldy = yt - oldx
        a1, b1 = v, acceleration(x, v, r)
        a2, b2 = v + h*b1/2, acceleration(x+h*a1/2, v+h*b1/2, r+h/2)
        a3, b3 = v + h*b2/2, acceleration(x+h*a2/2, v+h*b2/2, r+h/2)
        a4, b4 = v + h*b3, acceleration(x+h*a3, v+h*b3, r+h)
        x += h*(a1+2*a2+2*a3+a4)/6
        v += h*(b1+2*b2+2*b3+b4)/6
        r += h
        y = yt - x
        if not math.isfinite(y) or abs(y) > 1e4:
            return "unstable", math.nan, radius, r, y, v
        action += math.pi**2*h*(oldr**3*(oldv**2/2+w(oldy,a))+r**3*(v**2/2+w(y,a)))
        if math.isnan(radius) and oldy >= target and y < target:
            radius = oldr + (oldy-target)/(oldy-y)*h
        if y <= 0.0:
            return "over", action, radius, r, y, v
        if v < 0.0 and r > 2*h:
            return "under", action, radius, r, y, v
        if x < 1e-290 and r > 100.0:
            return "long", action, radius, r, y, v
    return "long", action, radius, r, y, v


def bounce(a, h=0.025, rmax=2500.0):
    if not 0.0 < a < 3.0/16.0:
        raise ValueError("require 0<a<3/16")
    logs = [-300.0 + 1.5*i for i in range(201)]
    kinds = [shoot(a, 10.0**x, h, rmax)[0] for x in logs]
    bracket = next(((lo, hi) for lo, hi, kl, kh in zip(logs, logs[1:], kinds, kinds[1:])
                    if {kl, kh} == {"over", "under"}), None)
    if bracket is None:
        raise RuntimeError("no resolved over/under bracket; adjust rmax or step")
    lo, hi = bracket
    if shoot(a, 10.0**lo, h, rmax)[0] != "over":
        lo, hi = hi, lo
    if shoot(a, 10.0**lo, h, rmax)[0] != "over":
        raise RuntimeError("invalid shooting bracket")
    for _ in range(80):
        old_lo, old_hi = lo, hi
        mid = (old_lo + old_hi) / 2.0
        status = shoot(a, 10.0**mid, h, rmax)[0]
        if status == "over":
            lo = mid
        elif status in ("under", "long"):
            hi = mid
        else:
            raise RuntimeError("unstable trajectory inside shooting bracket")
        if hi - lo < 5e-14 or mid in (old_lo, old_hi):
            break
    status, action, radius, event_r, event_y, event_v = shoot(a, 10.0**hi, h, rmax)
    if status != "under":
        raise RuntimeError(f"final undershoot was not resolved (status={status})")
    # In the linear false-vacuum tail y ~ exp(-sqrt(a) r)/r^(3/2),
    # its omitted action is O(pi^2 r^3 sqrt(a) y^2). This estimate is a
    # convergence diagnostic, not a rigorous global error bound.
    tail_est = math.pi**2 * event_r**3 * math.sqrt(a) * event_y**2
    tail_ratio = tail_est / action if math.isfinite(action) and action > 0.0 else math.inf
    if not math.isfinite(tail_ratio) or tail_ratio > 1e-6:
        raise RuntimeError(
            f"false-vacuum tail unresolved: estimated tail/action={tail_ratio:.3g}"
        )
    return action, radius


def thin_wall_action(a):
    _, yt = extrema(a)
    delta = -w(yt, a)
    sigma = 9.0 / (64.0 * math.sqrt(3.0))
    return 27.0*math.pi**2*sigma**4/(2.0*delta**3)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--step", type=float, default=0.025)
    p.add_argument("--rmax", type=float, default=2500.0)
    p.add_argument("--values", type=float, nargs="*", default=[.05,.10,.14,.16,.17,.18,.185])
    args = p.parse_args()
    if args.step <= 0.0 or args.rmax <= 0.0:
        p.error("step and rmax must be positive")
    print("a       R50          B/(f/E*)^4    B_TW/(f/E*)^4  B/B_TW")
    for a in args.values:
        try:
            action, radius = bounce(a, args.step, args.rmax)
            tw = thin_wall_action(a)
            print(f"{a:.6f} {radius:10.5g} {action:14.7g} {tw:16.7g} {action/tw:8.5f}")
        except (RuntimeError, ValueError) as exc:
            print(f"{a:.6f} unresolved: {exc}")


if __name__ == "__main__":
    main()
