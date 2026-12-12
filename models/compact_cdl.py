"""Nonconstant compact two-field CDL candidates. Run python -m models.compact_cdl.

Requires the NumPy/SciPy pins in research/expansion-screening-2026-12-12.
The result is an action coefficient, not a decay rate or a negative-mode count.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
import math

import numpy as np
from scipy.integrate import simpson, solve_bvp
from scipy.optimize import root

from .cdl_bounce import hawking_moss_diagnostic
from .two_field_cdl import (
    TwoFieldParams, d2w_partials, dw_du, dw_dx, evolve_open_flrw, w_potential,
)

REFERENCE = TwoFieldParams(a_high=0.055, kappa=0.02, u_f=0.5, eps_g=0.1, w0=0.1)


@dataclass(frozen=True)
class Extremum:
    x: float
    u: float
    energy: float
    masses_sq: tuple[float, float]


@dataclass(frozen=True)
class CompactSolution:
    params: TwoFieldParams
    length: float
    action_coeff: float
    trace_action_coeff: float
    hm_coeff: float
    hm_scalar_negatives: int
    barrier: Extremum
    daughter: Extremum
    max_constraint: float
    max_field_residual: float
    max_pole_error: float
    nodes: int
    r: np.ndarray
    x: np.ndarray
    u: np.ndarray
    b: np.ndarray
    dx: np.ndarray
    du: np.ndarray
    db: np.ndarray


@dataclass(frozen=True)
class InteriorBound:
    """Dimensionless lower bounds for expanding continuations with no added energy."""

    potential_floor: float
    pole_energy: float
    min_acceleration_over_a: float
    max_radiation_over_floor: float


def interior_bound(sol: CompactSolution) -> InteriorBound:
    """Certify a potential floor using a quadratic envelope of the clock coupling.

    Assumes the same W throughout and positive additional fluids with |p| <= rho,
    initially absent, fed only by transfer out of the scalars. See docs/32.
    """
    p = sol.params
    a = p.a_high - 2 * p.kappa * p.u_f**2
    if p.kappa < 0 or a < 0:
        raise ValueError("This lower bound needs kappa >= 0 and a_high >= 2 kappa u_f^2")
    if p.kappa > 0 and (p.lam_u <= 0 or
                         p.m_u2 / (2 * p.kappa) < 6 * (0.25 + p.kappa**2 / p.lam_u)):
        raise ValueError("The quartic envelope does not bound the large-field region")
    minimum = 0.0
    if a < 0.25:
        z = (1 + math.sqrt(1 - 4 * a)) / 2
        minimum = min(0.0, z * (0.5 * a + z * (-0.25 + z / 6)))
    floor = p.w0 + minimum
    if floor <= 0:
        raise ValueError("No strictly positive potential floor established")
    initial = float(w_potential(sol.x[0], sol.u[0], p))
    return InteriorBound(floor, initial, p.eps_g * (3 * floor - 2 * initial),
                         (initial - floor) / floor)


@dataclass(frozen=True)
class FrozenMetricCheck:
    """Rayleigh quotients on the field derivative, with metric variations suppressed."""

    radial: float
    dipole: float
    dipole_identity: float


def frozen_metric_check(sol: CompactSolution) -> FrozenMetricCheck:
    """Compare the fixed-geometry dipole form to the Einstein-equation identity.

    This scalar restriction omits the metric constraints and is unsuitable for
    counting physical decay modes. The integrated form is regular at both poles.
    """
    r, x, u, b = sol.r, sol.x, sol.u, sol.b
    dx, du, p = sol.dx, sol.du, sol.params
    xx, xu, uu = d2w_partials(x, u, p)
    # Calculate second derivatives independently from sampled first derivatives.
    ddx, ddu = np.gradient(dx, r, edge_order=2), np.gradient(du, r, edge_order=2)
    speed2 = dx**2 + du**2
    norm = simpson(b**3 * speed2, x=r)
    if not norm > 0:
        raise ValueError("A nonconstant profile is required")
    kinetic = ddx**2 + ddu**2
    mass = xx * dx**2 + 2 * xu * dx * du + uu * du**2
    radial = simpson(b**3 * (kinetic + mass), x=r) / norm
    dipole = radial + 3 * simpson(b * speed2, x=r) / norm
    direct = -4.5 * p.eps_g * simpson(b**3 * speed2**2, x=r) / norm
    return FrozenMetricCheck(float(radial), float(dipole), float(direct))


def _stationary(p: TwoFieldParams, outer: bool) -> Extremum:
    """Find both-field stationary points, starting from the fixed-u slice."""
    sign = 1 if outer else -1
    seed = math.sqrt((1 + sign * math.sqrt(1 - 4 * p.a_eff_false)) / 2)
    result = root(lambda q: [dw_dx(*q, p), dw_du(*q, p)], [seed, p.u_f], tol=1e-12)
    x, u = map(float, result.x)
    xx, xu, uu = d2w_partials(x, u, p)
    gap = math.hypot(xx - uu, 2 * xu)
    masses = ((xx + uu - gap) / 2, (xx + uu + gap) / 2)
    if not (x > 0 and max(abs(result.fun)) < 1e-10 and masses[1] > 0 and sign * masses[0] > 0):
        raise RuntimeError("Could not identify the requested stationary branch")
    return Extremum(x, u, w_potential(x, u, p), masses)


def solve_compact_cdl(p: TwoFieldParams = REFERENCE, *, nodes: int = 301,
                      tol: float = 1e-8, seed_radius: float = 4.5,
                      seed_height: float = 0.75) -> CompactSolution:
    """Collocate on s=r/L with unknown L. Select a positive, decreasing one-pass branch."""
    if not (0 < p.a_eff_false < 3 / 16 and p.eps_g > 0 and 0 < p.w0 < math.inf):
        raise ValueError("Require 0 < a_eff,F < 3/16, eps_g > 0 and finite w0 > 0")
    if p.kappa > 0 and p.lam_u == 0:
        raise ValueError("Unbounded potential along u for sufficiently large x")
    if not (nodes >= 21 and 0 < tol <= 1e-4 and 0 < seed_radius < math.inf
            and 0 < seed_height < math.inf):
        raise ValueError("Invalid grid, tolerance or seed")
    top, minimum = _stationary(p, False), _stationary(p, True)
    if not (minimum.energy < p.w0 < top.energy and top.x < minimum.x):
        raise ValueError("Expected a lower minimum separated by a barrier")
    xx, xu, uu = d2w_partials(top.x, top.u, p)
    hm = hawking_moss_diagnostic(p.w0, top.energy, 1 / math.sqrt(3 * p.eps_g), uu, xx, xu)

    def equations(s, state, length):
        x, u, dx, du, b, db = state
        wx, wu = dw_dx(x, u, p), dw_du(x, u, p)
        poles = (s == 0) | (s == 1)
        drag = 3 * db / np.where(poles, 1.0, b)
        return length[0] * np.array([
            dx, du, np.where(poles, wx / 4, wx - drag * dx),
            np.where(poles, wu / 4, wu - drag * du),
            db, -p.eps_g * b * (dx**2 + du**2 + w_potential(x, u, p)),
        ])

    def boundaries(left, right, length):
        # The constraint fixes db at the second pole. Keep it as a diagnostic.
        return np.array([left[2], left[3], left[4], left[5] - 1, right[2], right[3], right[4]])

    s = np.linspace(0, 1, nodes)
    h_f = math.sqrt(p.eps_g * p.w0)
    length0 = math.pi / h_f
    r = length0 * s
    x = seed_height / (1 + (r / seed_radius)**3)
    initial = np.array([x, np.full_like(s, p.u_f), np.gradient(x, r), np.zeros_like(s),
                        np.sin(math.pi * s) / h_f, np.cos(math.pi * s)])
    solution = solve_bvp(equations, boundaries, s, initial, p=[length0], tol=tol,
                         max_nodes=max(12000, 4 * nodes))
    if not solution.success:
        raise RuntimeError(f"Unresolved compact solution: {solution.message}")
    length = float(solution.p[0])
    # Resample independently of the adaptive collocation mesh for both action formulas.
    grid = np.linspace(0, 1, max(4097, 4 * len(solution.x) + 1))
    r = length * grid
    fields = solution.sol(grid)
    x, u, dx, du, b, db = fields
    if not (length > 0 and np.isfinite(fields).all() and np.all(b[1:-1] > 0)
            and x[0] > top.x > x[-1] > 0 and np.max(dx) < 10 * tol
            and x[0] - x[-1] > 100 * tol and w_potential(x[0], u[0], p) < p.w0):
        raise RuntimeError("Rejected constant, oscillating or wrong-pole branch")
    kinetic = (dx**2 + du**2) / 2
    potential = w_potential(x, u, p)
    constraint = np.max(abs(db**2 - 1 - p.eps_g * b**2 * (kinetic - potential)))
    pole_error = max(abs(db[-1] + 1),
                     np.max(abs(boundaries(fields[:, 0], fields[:, -1], solution.p))))
    defects = (solution.sol(grid, 1) - equations(grid, fields, solution.p)) / length
    field_error = np.max(abs(defects[:4]))
    false = -4 / (3 * p.eps_g**2 * p.w0)
    reduced = b**3 * (kinetic + potential) - b * (1 + db**2) / p.eps_g
    coeff = 2 * math.pi**2 * (simpson(reduced, x=r) - false)
    trace = 2 * math.pi**2 * (simpson(-b**3 * potential, x=r) - false)
    if not (max(constraint, pole_error, field_error) < 50 * tol and coeff > 0
            and abs(trace - coeff) < max(1e-7, 100 * tol) * coeff):
        raise RuntimeError("Constraint, pole, field or action check failed. Refine the mesh.")
    return CompactSolution(p, length, float(coeff), float(trace), hm.b_hm,
                           hm.negative_mode_multiplicity, top, minimum, float(constraint),
                           float(field_error), float(pole_error), len(solution.x), r, x, u, b, dx, du, db)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--w0", nargs="+", type=float, default=[0.1, 0.15, 0.2])
    parser.add_argument("--kappa", type=float, default=REFERENCE.kappa)
    parser.add_argument("--eps-g", type=float, default=REFERENCE.eps_g)
    parser.add_argument("--tol", type=float, default=1e-8)
    parser.add_argument("--nodes", type=int, default=301)
    args = parser.parse_args()
    for w0 in args.w0:
        p = TwoFieldParams(a_high=0.05 + args.kappa * REFERENCE.u_f**2, kappa=args.kappa,
                           u_f=REFERENCE.u_f, eps_g=args.eps_g, w0=w0)
        res = solve_compact_cdl(p, tol=args.tol, nodes=args.nodes)
        check = frozen_metric_check(res)
        interior = evolve_open_flrw(float(res.x[0]), float(res.u[0]), p, t_max=40)
        print(f"w0={w0:.5g} nodes={res.nodes} L={res.length:.10f} "
              f"poles=({res.x[0]:.10g},{res.u[0]:.10g}) -> ({res.x[-1]:.10g},{res.u[-1]:.10g})")
        print(f"B/(F/E_F)^4={res.action_coeff:.10f} trace={res.trace_action_coeff:.10f} "
              f"HM={res.hm_coeff:.8f} HM scalar negatives={res.hm_scalar_negatives}")
        try:
            bound = interior_bound(res)
        except ValueError as exc:
            print(f"Interior bound unavailable: {exc}")
        else:
            print(f"W_floor={bound.potential_floor:.10g} W_pole={bound.pole_energy:.10g} "
                  f"min(a_ddot/a)={bound.min_acceleration_over_a:.10g} "
                  f"max(radiation/W_floor)={bound.max_radiation_over_floor:.9g}")
        print(f"Frozen metric only: radial={check.radial:.9g} dipole={check.dipole:.9g} "
              f"dipole identity={check.dipole_identity:.9g}")
        print(f"constraint={res.max_constraint:.3g} poles={res.max_pole_error:.3g} "
              f"fields={res.max_field_residual:.3g} FLRW(t={interior.t_final:.3f}) "
              f"a={interior.a_final:.7g} N_acc={interior.e_folds_accelerated:.6g} "
              f"N_acc_after_curvature={interior.e_folds_after_curvature:.7g} "
              f"constraint={interior.max_constraint_residual:.3g}")


if __name__ == "__main__":
    main()
