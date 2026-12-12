#!/usr/bin/env python3
"""Nonlinear symmetron in a planar cavity between semi-infinite walls.

In dimensionless coordinates the gap satisfies u'' = -u + u**3. The default
walls satisfy u'' = gamma**2*u + u**3 and both fields and derivatives are
continuous. The optional linear wall omits its cubic term. The wall model,
infinite planar geometry and prescribed density step are idealizations.

Run ``python3 -B -m models.screening.planar_cavity`` from the repository root.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
import math
from typing import Callable


def _simpson(f: Callable[[float], float], start: float, end: float,
             tolerance: float, max_depth: int = 30) -> float:
    """Adaptive Simpson integration with a local absolute error budget."""
    if start == end:
        return 0.0
    middle = (start + end) / 2
    fa, fm, fb = f(start), f(middle), f(end)
    whole = (end - start) * (fa + 4 * fm + fb) / 6
    stack = [(start, end, fa, fm, fb, whole, tolerance, 0)]
    result = []
    while stack:
        left, right, fl, fc, fr, old, tol, depth = stack.pop()
        center = (left + right) / 2
        q1, q3 = (left + center) / 2, (center + right) / 2
        if q1 == left or q3 == right:
            result.append(old)
            continue
        f1, f3 = f(q1), f(q3)
        a = (center - left) * (fl + 4 * f1 + fc) / 6
        b = (right - center) * (fc + 4 * f3 + fr) / 6
        error = a + b - old
        if abs(error) <= 15 * tol:
            result.append(a + b + error / 15)
        elif depth >= max_depth:
            raise RuntimeError("quadrature failed to converge; refine or reduce width")
        else:
            stack.append((center, right, fc, f3, fr, b, tol / 2, depth + 1))
            stack.append((left, center, fl, f1, fc, a, tol / 2, depth + 1))
    return math.fsum(result)


def critical_length(gamma: float) -> float:
    """Return the dimensionless width Lc=2 atan(gamma) for finite wall mass."""
    if not (0 < gamma < math.inf):
        raise ValueError("gamma must be positive and finite")
    return 2 * math.atan(gamma)


def _wall_angle(a: float, gamma: float, nonlinear_wall: bool) -> tuple[float, float, float]:
    """Return beta, sin(beta), cos(beta), with a = u(0)**2."""
    if nonlinear_wall:
        # Matching gives cos(beta)^2 = (1-a/2)/(1+gamma^2).
        beta = math.atan2(math.hypot(gamma, math.sqrt(a / 2)), math.sqrt(1 - a / 2))
        hyp = math.hypot(1, gamma)
        return beta, math.hypot(gamma, math.sqrt(a / 2)) / hyp, math.sqrt(1 - a / 2) / hyp

    # Linear wall. Solve for z=sin(beta)^2 without subtracting nearly equal roots.
    if gamma > 1:
        inverse = 1 / gamma
        v = 1 + (1 - a) * inverse**2
        sine = math.sqrt(2 / (v + math.hypot(v, math.sqrt(2 * a) * inverse)))
    else:
        v = 1 - a + gamma**2
        sine = math.sqrt(2) * gamma / math.sqrt(v + math.hypot(v, gamma * math.sqrt(2 * a)))
    hyp = math.hypot(1, gamma)
    inv = 1 / hyp
    wall_sine = gamma / hyp
    scaled_root = math.hypot((1 - a) * inv**2, wall_sine * math.sqrt(2 * inv**2 + wall_sine**2))
    cosine = math.sqrt(2 - a) * inv / math.sqrt(1 + scaled_root)
    return math.atan2(sine, cosine), sine, cosine


def _width_excess(a: float, gamma: float, nonlinear_wall: bool, tol: float) -> float:
    """L(a)-Lc, retaining precision near the bifurcation at a=0."""
    if a == 0:
        return 0.0
    beta, sine, cosine = _wall_angle(a, gamma, nonlinear_wall)
    hyp = math.hypot(1, gamma)
    sin_alpha, cos_alpha = gamma / hyp, 1 / hyp
    cos_difference = cosine * cos_alpha + sine * sin_alpha
    if nonlinear_wall:
        # Rationalize sin(beta-alpha) to avoid subtracting the two small angles.
        numerator = a / 4
        denominator = math.hypot(gamma, math.sqrt(a / 2)) / 2 + gamma / 2 * math.sqrt(1 - a / 2)
        sin_difference = numerator / denominator
    else:
        # The matching equation implies sin²(beta)-sin²(alpha)=
        # a*sin²(beta)*(1-sin²(beta)/2)/(1+gamma²).
        sin_sum = sine * cos_alpha + cosine * sin_alpha
        sin_difference = a * (sine / sin_sum) * sine * (1 - sine**2 / 2) * cos_alpha**2
    delta_angle = math.atan2(sin_difference, cos_difference)

    def integrand_minus_one(t: float) -> float:
        sine_t = math.sin(t)
        correction = a * (1 - 0.5 * sine_t**2)
        root = math.sqrt((1 - a) + 0.5 * a * sine_t**2)
        return correction / (root * (1 + root))

    integral = _simpson(integrand_minus_one, 0, beta, tol * a)
    return 2 * (delta_angle + integral)


@dataclass(frozen=True)
class PlanarCavityResult:
    """Static positive branch or symmetric vacuum for the prescribed wall model."""

    length: float
    gamma: float
    nonlinear_wall: bool
    critical_length: float
    center: float
    center_squared: float
    surface: float
    surface_slope: float
    energy: float
    gap_pressure: float
    tolerance: float
    phase: str

    @property
    def energy_resolved(self) -> bool:
        """Whether relative energy is distinguishable from zero in float arithmetic."""
        return self.phase != "broken" or self.energy < 0

    @property
    def pressure_relative_to_broken_bulk(self) -> float:
        """Excess relative to a homogeneous broken-phase bulk, not a plate experiment.

        A plate force requires a separately specified exterior. For the same
        broken-phase potential on the outer face, this quantity gives the net
        normal pressure in the ideal infinite-thickness limit.
        """
        return -0.25 * (1 - self.center_squared) ** 2

    def _angle_at(self, x: float) -> float:
        """Invert the first integral for 0 <= x < L/2."""
        if x == 0:
            return 0.0
        a = self.center_squared
        beta, _, _ = _wall_angle(a, self.gamma, self.nonlinear_wall)

        def correction(t: float) -> float:
            sine_t = math.sin(t)
            ratio = a * (1 - 0.5 * sine_t**2)
            root = math.sqrt((1 - a) + 0.5 * a * sine_t**2)
            return ratio / (root * (1 + root))

        lo, hi = 0.0, beta
        for _ in range(90):
            mid = (lo + hi) / 2
            if mid == lo or mid == hi:
                break
            dist = mid + _simpson(correction, 0, mid, self.tolerance * max(a, 1e-300))
            if dist < x:
                lo = mid
            else:
                hi = mid
            if hi - lo <= self.tolerance * beta:
                break
        return (lo + hi) / 2

    def field_at(self, x: float) -> float:
        """Evaluate the even field profile at a dimensionless position."""
        if not math.isfinite(x):
            raise ValueError("position must be finite")
        if self.center == 0:
            return 0.0
        distance = abs(x)
        half = self.length / 2
        if distance < half:
            return self.center * math.cos(self._angle_at(distance))
        d = distance - half
        if not self.nonlinear_wall:
            return self.surface * math.exp(-self.gamma * d)
        # Stable form of the csch solution. The factor 1-r² is rationalized.
        scaled_distance = self.gamma * d
        if scaled_distance > 700:
            return 0.0
        mass = math.hypot(self.gamma, self.surface / math.sqrt(2))
        ratio = self.gamma / mass
        one_minus_r2 = 2 * ratio / (1 + ratio)
        denominator = one_minus_r2 + (1 - one_minus_r2) * (-math.expm1(-2 * scaled_distance))
        return self.surface * math.exp(-scaled_distance) * one_minus_r2 / denominator

    def derivative_at(self, x: float) -> float:
        """Evaluate the odd spatial derivative using the conserved first integral."""
        if not math.isfinite(x):
            raise ValueError("position must be finite")
        if x == 0 or self.center == 0:
            return 0.0
        u = self.field_at(x)
        if abs(x) < self.length / 2:
            # Angle form avoids subtracting two nearly equal fields near x=0.
            angle = self._angle_at(abs(x))
            a = self.center_squared
            slope = self.center * math.sin(angle) * math.sqrt(1 - a + a * math.sin(angle)**2 / 2)
        elif self.nonlinear_wall:
            slope = u * math.hypot(self.gamma, u / math.sqrt(2))
        else:
            slope = self.gamma * u
        return -math.copysign(slope, x)


def solve_planar_cavity(length: float, gamma: float, *, nonlinear_wall: bool = True,
                        tol: float = 1e-10) -> PlanarCavityResult:
    """Solve the nodeless even branch, with a symmetric solution at/below Lc.

    ``energy`` is the total dimensionless energy relative to u=0, including both
    semi-infinite walls. ``gap_pressure`` is minus its derivative with respect
    to L. Its zero-field reference is not the force between plates in broken
    vacuum; see ``pressure_relative_to_broken_bulk`` and the documentation.
    The nodeless branch has a separate negative partner by Z2 symmetry. Oscillating
    solutions and finite-thickness walls are outside the scope of this solver.
    """
    if not (0 < length < math.inf and 0 < gamma < math.inf):
        raise ValueError("length and gamma must be positive and finite")
    if not 1e-13 <= tol <= 1e-4:
        raise ValueError("tol must lie between 1e-13 and 1e-4")
    if not isinstance(nonlinear_wall, bool):
        raise ValueError("nonlinear_wall must be a bool")
    critical = critical_length(gamma)
    if length <= critical:
        phase = "critical" if length == critical else "symmetric"
        return PlanarCavityResult(length, gamma, nonlinear_wall, critical,
                                  0, 0, 0, 0, 0, 0, tol, phase)

    target = length - critical
    lo, hi = 0.0, 0.5
    # Near the bifurcation the analytic slope gives an efficient bracket even
    # when the wall mass and central amplitude are very small.
    if target < 0.01:
        alpha = critical / 2
        hyp = math.hypot(1, gamma)
        wall_sine, wall_cosine = gamma / hyp, 1 / hyp
        common = 3 * alpha / 4
        if nonlinear_wall:
            tangent = 0.5 / gamma + common + wall_sine * wall_cosine / 4
        else:
            tangent = common + wall_sine * wall_cosine * (3 + 2 * wall_cosine**2) / 4
        estimate = target / tangent
        if 0 < estimate < 0.25:
            hi = 2 * estimate
    while _width_excess(hi, gamma, nonlinear_wall, tol / 20) < target:
        lo = hi
        hi = (1 + hi) / 2
        if hi >= 1:
            raise RuntimeError("central field is indistinguishable from 1 at machine precision")
    for _ in range(250):
        mid = (lo + hi) / 2
        if mid in (lo, hi):
            raise RuntimeError("central field cannot resolve the requested width in double precision")
        excess = _width_excess(mid, gamma, nonlinear_wall, tol / 20)
        if abs(excess - target) <= tol * target:
            break
        if excess < target:
            lo = mid
        else:
            hi = mid
    else:
        raise RuntimeError("could not resolve the central field")

    a = mid
    beta, _, cosine = _wall_angle(a, gamma, nonlinear_wall)
    center = math.sqrt(a)
    surface = center * cosine
    mass = math.hypot(gamma, surface / math.sqrt(2)) if nonlinear_wall else gamma
    slope = -surface * mass

    def integrand(t: float) -> float:
        sine_t = math.sin(t)
        root = math.sqrt((1 - a) + 0.5 * a * sine_t**2)
        return math.cos(t)**4 / root

    quartic_half = a*a * _simpson(integrand, 0, beta, tol / 20)
    energy = -0.5 * quartic_half
    if nonlinear_wall:
        # Integral on one wall equals 4*d²*(gamma+d/3), d=sqrt(gamma²+u_s²/2)-gamma.
        d = (surface**2 / 2) / (mass + gamma)
        energy -= 2 * d*d * (gamma + d / 3)
    gap_pressure = 0.5 * a * (1 - a / 2)
    return PlanarCavityResult(length, gamma, nonlinear_wall, critical,
                              center, a, surface, slope, energy, gap_pressure, tol, "broken")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gamma", type=float, default=1.0, help="wall mass / interior mass")
    parser.add_argument("--length", type=float, nargs="+", default=[1.0, 2.0, 3.0, 5.0])
    parser.add_argument("--linear-wall", action="store_true", help="omit the quartic term in the walls")
    parser.add_argument("--tol", type=float, default=1e-10)
    args = parser.parse_args()
    print("Nonlinear symmetron gap; wall=" + ("linear" if args.linear_wall else "quartic"))
    for length in args.length:
        res = solve_planar_cavity(length, args.gamma, nonlinear_wall=not args.linear_wall, tol=args.tol)
        print(f"L={length:.12g} gamma={args.gamma:.6g} Lc={res.critical_length:.12g} "
              f"phase={res.phase} u0={res.center:.9g} u_wall={res.surface:.9g} "
              f"energy={res.energy:.9g} minus_dE_dL={res.gap_pressure:.9g} "
              f"pressure_vs_broken_bulk={res.pressure_relative_to_broken_bulk:.9g} "
              f"energy_resolved={res.energy_resolved}")


if __name__ == "__main__":
    main()
