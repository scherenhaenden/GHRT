#!/usr/bin/env python3
"""Algebraic density sweep for the GHRT-VPT sextic toy potential."""
from __future__ import annotations

import argparse
import csv
import math
import sys


def potential(y: float, a: float) -> float:
    z = y * y
    return a * z / 2.0 - z * z / 4.0 + z * z * z / 6.0


def classify(a: float) -> dict[str, float | str]:
    """Classify homogeneous extrema at fixed a; no transition rates."""
    if a < 0.0:
        z = (1.0 + math.sqrt(1.0 - 4.0 * a)) / 2.0
        y = math.sqrt(z)
        return {"phase": "origin_unstable_outer_minima", "barrier": math.nan,
                "outer": y, "delta_W": potential(y, a)}
    if a == 0.0:
        return {"phase": "origin_marginal_unstable", "barrier": math.nan,
                "outer": 1.0, "delta_W": -1.0 / 12.0}
    if a < 0.25:
        root = math.sqrt(1.0 - 4.0 * a)
        zm, zp = (1.0 - root) / 2.0, (1.0 + root) / 2.0
        ym, yp = math.sqrt(zm), math.sqrt(zp)
        if a < 3.0 / 16.0:
            phase = "origin_metastable_outer_global"
        elif a == 3.0 / 16.0:
            phase = "degenerate_minima"
        else:
            phase = "origin_global_outer_metastable"
        return {"phase": phase, "barrier": ym, "outer": yp,
                "delta_W": potential(yp, a)}
    if a == 0.25:
        y = math.sqrt(0.5)
        return {"phase": "outer_extrema_merge", "barrier": y,
                "outer": y, "delta_W": 1.0 / 48.0}
    return {"phase": "origin_only_minimum", "barrier": math.nan,
            "outer": math.nan, "delta_W": math.nan}


def critical_density(a_critical: float, a0: float, f_over_m: float) -> float | None:
    """Return q=rho*/E_*^4 at the threshold, if q is nonnegative."""
    if f_over_m <= 0.0:
        raise ValueError("f/M must be positive")
    q = (a_critical - a0) / f_over_m**2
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
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--a0", type=float, default=0.18)
    parser.add_argument("--f-over-m", type=float, default=1.0)
    parser.add_argument("--q-max", type=float, default=0.1)
    parser.add_argument("--steps", type=int, default=21)
    args = parser.parse_args()
    if args.f_over_m <= 0.0 or args.q_max < 0.0 or args.steps < 2:
        parser.error("require f/M>0, q-max>=0, and steps>=2")

    self_check()
    out = csv.writer(sys.stdout)
    out.writerow(("q=rho*/E_*^4", "a", "phase", "y_barrier", "y_outer", "delta_W"))
    for i in range(args.steps):
        q = args.q_max * i / (args.steps - 1)
        a = args.a0 + q * args.f_over_m**2
        row = classify(a)
        vals = [row[key] for key in ("barrier", "outer", "delta_W")]
        out.writerow((f"{q:.10g}", f"{a:.10g}", row["phase"],
                      *("" if not math.isfinite(float(v)) else f"{float(v):.10g}" for v in vals)))
    print("# analytic thresholds in q=rho*/E_*^4:", file=sys.stderr)
    for threshold, name in ((0.0, "origin spinodal"), (3.0 / 16.0, "degeneracy"),
                            (0.25, "outer-extrema merger")):
        q = critical_density(threshold, args.a0, args.f_over_m)
        print(f"# {name}: " + ("outside q>=0" if q is None else f"{q:.10g}"), file=sys.stderr)


if __name__ == "__main__":
    main()
