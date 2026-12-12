#!/usr/bin/env python3
"""Algebraic density sweep for the GHRT-VPT sextic toy potential."""
from __future__ import annotations

import argparse
import csv
import math
import sys


def outer_energy(z: float, a: float) -> float:
    """W(outer)-W(0), using (z-3/4)(z-1/4)=3/16-a at an extremum."""
    return z * z * (a - 3.0 / 16.0) / (3.0 * (z - 0.25))


def classify(a: float) -> dict[str, float | str]:
    """Classify homogeneous extrema at fixed a; no transition rates."""
    if not math.isfinite(a):
        raise ValueError("require finite a")
    if a < 0.0:
        z = 0.5 + math.sqrt(0.25 - a)
        y = math.sqrt(z)
        return {"phase": "origin_unstable_outer_minima", "barrier": math.nan,
                "outer": y, "delta_W": outer_energy(z, a)}
    if a == 0.0:
        return {"phase": "origin_marginal_unstable", "barrier": math.nan,
                "outer": 1.0, "delta_W": -1.0 / 12.0}
    if a < 0.25:
        root = math.sqrt(1.0 - 4.0 * a)
        zm, zp = 2.0 * a / (1.0 + root), (1.0 + root) / 2.0
        ym, yp = math.sqrt(zm), math.sqrt(zp)
        if a < 3.0 / 16.0:
            phase = "origin_metastable_outer_global"
        elif a == 3.0 / 16.0:
            phase = "degenerate_minima"
        else:
            phase = "origin_global_outer_metastable"
        return {"phase": phase, "barrier": ym, "outer": yp,
                "delta_W": outer_energy(zp, a)}
    if a == 0.25:
        y = math.sqrt(0.5)
        return {"phase": "outer_extrema_merge", "barrier": y,
                "outer": y, "delta_W": 1.0 / 48.0}
    return {"phase": "origin_only_minimum", "barrier": math.nan,
            "outer": math.nan, "delta_W": math.nan}


def critical_density(a_critical: float, a0: float, f_over_m: float) -> float | None:
    """Return q=rho*/E_*^4 at the threshold, if q is nonnegative."""
    slope = f_over_m * f_over_m
    if not (math.isfinite(f_over_m) and f_over_m > 0.0 and 0.0 < slope < math.inf):
        raise ValueError("require positive finite f/M with representable square")
    q = (a_critical - a0) / slope
    return q if q >= 0.0 else None


def self_check() -> None:
    expected = {
        0.18: "origin_metastable_outer_global",
        3.0 / 16.0: "degenerate_minima",
        0.20: "origin_global_outer_metastable",
        0.25: "outer_extrema_merge",
        0.30: "origin_only_minimum",
        -0.01: "origin_unstable_outer_minima",
    }
    for a, label in expected.items():
        assert classify(a)["phase"] == label, (a, classify(a))
    assert abs(float(classify(3.0 / 16.0)["delta_W"])) < 1e-14
    assert abs(float(classify(0.18)["barrier"]) - 0.48520600665) < 1e-10
    assert abs(float(classify(0.18)["outer"]) - 0.87439986911) < 1e-10
    assert abs(float(critical_density(3.0 / 16.0, 0.18, 1.0)) - 0.0075) < 1e-14
    assert abs(float(critical_density(0.25, 0.18, 1.0)) - 0.07) < 1e-14


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, epilog="CSV: delta_W = W(outer)-W(origin)."
    )
    parser.add_argument("--a0", type=float, default=0.18)
    parser.add_argument("--f-over-m", type=float, default=1.0)
    parser.add_argument("--q-max", type=float, default=0.1)
    parser.add_argument("--steps", type=int, default=21)
    args = parser.parse_args()
    try:
        critical_density(0.0, args.a0, args.f_over_m)
    except ValueError as exc:
        parser.error(str(exc))
    slope = args.f_over_m * args.f_over_m
    if not (math.isfinite(args.a0) and math.isfinite(args.q_max)
            and math.isfinite(args.a0 + args.q_max * slope)
            and args.q_max >= 0.0 and args.steps >= 2):
        parser.error("require finite a0, q-max>=0, a(q-max), and steps>=2")

    self_check()
    out = csv.writer(sys.stdout)
    out.writerow(("q=rho*/E_*^4", "a", "phase", "y_barrier", "y_outer", "delta_W"))
    for i in range(args.steps):
        q = args.q_max * (i / (args.steps - 1))
        a = args.a0 + q * slope
        row = classify(a)
        vals = [row[key] for key in ("barrier", "outer", "delta_W")]
        out.writerow((f"{q:.10g}", f"{a:.10g}", row["phase"],
                      *("" if not math.isfinite(float(v)) else f"{float(v):.10g}" for v in vals)))
    print("# delta_W = W(outer)-W(origin)", file=sys.stderr)
    print("# analytic thresholds in q=rho*/E_*^4:", file=sys.stderr)
    for threshold, name in ((0.0, "origin spinodal"), (3.0 / 16.0, "degeneracy"),
                            (0.25, "outer-extrema merger")):
        q = critical_density(threshold, args.a0, args.f_over_m)
        print(f"# {name}: " + ("outside q>=0" if q is None else f"{q:.10g}"), file=sys.stderr)


if __name__ == "__main__":
    main()
