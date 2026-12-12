#!/usr/bin/env python3
"""Sub-Hubble linear perturbation growth solver for coupled symmetron dust (100% stdlib).

Implements the sub-Hubble coupled dust number-contrast equation from
``docs/topic7-linear-perturbations.md``:

    delta_n'' + (2 + h_N + s) delta_n'
        = (3/2) Omega_{m,E} [1 + 2 beta^2 k^2 / (k^2 + a_E^2 m_loc^2)] delta_n

with N = ln(a_E), s = alpha * chi' = b * u * w = C - 1, and beta = beta_v * u.
Explicitly supports both fixed-physical-density mass
``m_phys^2 = U_{,chi chi} + alpha_{,chi} rho_E`` and fixed-auxiliary-density
mass ``m_aux^2 = U_{,chi chi} + (alpha_{,chi} + alpha^2) rho_E``, which differ
by ``alpha^2 rho_E``.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
import math
from typing import Sequence

if __package__:
    from ..background.symmetron_background import (
        BackgroundParams,
        BackgroundResult,
        BackgroundSample,
        rk45_integrate,
        solve_background,
    )
else:
    import pathlib
    import sys

    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2]))
    from models.background.symmetron_background import (
        BackgroundParams,
        BackgroundResult,
        BackgroundSample,
        rk45_integrate,
        solve_background,
    )


C_KMS = 299_792.458  # km / s


def local_mass_squared(
    sample: BackgroundSample,
    params: BackgroundParams,
    mass_def: str = "physical",
) -> float:
    """Return m_loc^2 in units of H_ref^2 for ``mass_def`` in {'physical', 'auxiliary'}.

    In H_ref^2 units (M_Pl = H_ref = 1):
        U_{,chi chi} = mu^2 (3 u^2 - 1)
        alpha_{,chi} rho_E = mu^2 d A
        alpha^2 rho_E = mu^2 d A (b u^2)
    where d = (a_* / a_E)^3 and A = exp(b u^2 / 2).
    """
    d = (params.a_star / sample.a_e) ** 3
    mu2 = params.mu2_over_href2
    u2 = sample.u * sample.u
    base = 3.0 * u2 - 1.0 + d * sample.a_conf
    if mass_def == "physical":
        return mu2 * base
    if mass_def == "auxiliary":
        return mu2 * (base + d * sample.a_conf * params.b * u2)
    raise ValueError(f"Unknown mass_def {mass_def!r}; expected 'physical' or 'auxiliary'")


def compton_scale_mpc_inv(
    sample: BackgroundSample,
    params: BackgroundParams,
    mass_def: str = "physical",
) -> float:
    """Return comoving Compton scale a_E * m_loc in Mpc^-1."""
    m2 = local_mass_squared(sample, params, mass_def=mass_def)
    if m2 <= 0.0:
        raise ValueError(f"Tachyonic scalar mass m_loc^2={m2} <= 0 at a_E={sample.a_e}")
    return sample.a_e * math.sqrt(m2) * (params.h_ref / C_KMS)


def geff_over_gn(
    k_mpc_inv: float,
    sample: BackgroundSample,
    params: BackgroundParams,
    mass_def: str = "physical",
) -> float:
    """Return quasi-static G_eff(k, a) / G_N = 1 + 2 beta^2 k^2 / (k^2 + a^2 m_loc^2)."""
    if k_mpc_inv < 0.0 or not math.isfinite(k_mpc_inv):
        raise ValueError("k_mpc_inv must be non-negative and finite")
    if k_mpc_inv == 0.0 or sample.beta_eff == 0.0:
        return 1.0
    m2 = local_mass_squared(sample, params, mass_def=mass_def)
    if m2 <= 0.0:
        raise ValueError(f"Tachyonic scalar mass m_loc^2={m2} <= 0 at a_E={sample.a_e}")
    a_m_sq = (sample.a_e * (params.h_ref / C_KMS)) ** 2 * m2
    k2 = k_mpc_inv * k_mpc_inv
    return 1.0 + 2.0 * (sample.beta_eff ** 2) * k2 / (k2 + a_m_sq)


@dataclass(frozen=True)
class GrowthSample:
    """Linear growth state at a single N = ln(a_E)."""

    n: float
    z_j: float
    delta: float
    delta_p: float
    f_g: float
    geff_gn: float


@dataclass(frozen=True)
class GrowthCurve:
    """Linear growth history for a single comoving wavenumber k."""

    k_mpc_inv: float
    mass_def: str
    samples: tuple[GrowthSample, ...]
    lcdm_samples: tuple[GrowthSample, ...]
    regime_warnings: tuple[str, ...] = ()

    @property
    def f_g0(self) -> float:
        return self.samples[-1].f_g

    @property
    def geff_gn0(self) -> float:
        return self.samples[-1].geff_gn

    @property
    def fs8_ratio_0(self) -> float:
        """Legacy alias for a single-mode ratio, without sigma8 smoothing."""
        return self.fd_ratio_0

    @property
    def fd_ratio_0(self) -> float:
        s = self.samples[-1]
        l = self.lcdm_samples[-1]
        return (s.f_g * s.delta) / (l.f_g * l.delta)


def smoothed_growth(modes: Sequence[tuple[float, float, float, float]],
                    radius_mpc: float) -> tuple[float, float]:
    """Return sigma_R and d sigma_R / d ln a_J at one shared epoch.

    Rows are increasing (k [1/Mpc], initial dimensionless power, D(k), f_J(k)).
    Integrate over the supplied log-k range. The caller must test both tails.
    """
    if not 0 < radius_mpc < math.inf or len(modes) < 2:
        raise ValueError("Require a finite positive radius and at least two modes")
    previous = None
    variance = weighted = 0.0
    for k, power, growth, rate in modes:
        if not (all(map(math.isfinite, (k, power, growth, rate))) and k > 0 and power >= 0):
            raise ValueError("Require finite modes, positive k and nonnegative power")
        x = k * radius_mpc
        window = (1 - x**2 / 10 + x**4 / 280 if x < 1e-2
                  else 3 * (math.sin(x) - x * math.cos(x)) / x**3)
        weight = power * (growth * window)**2
        if previous is not None:
            k0, w0, rate0 = previous
            if k <= k0:
                raise ValueError("Require strictly increasing k")
            interval = math.log(k / k0) / 2
            variance += interval * (w0 + weight)
            weighted += interval * (rate0 * w0 + rate * weight)
        previous = k, weight, rate
    if variance <= 0:
        raise ValueError("Zero smoothed power")
    sigma = math.sqrt(variance)
    return sigma, weighted / sigma


def _hermite_grid_eval(
    ts: Sequence[float],
    ys: Sequence[tuple[float, ...]],
    dys: Sequence[tuple[float, ...]],
    n_grid: Sequence[float],
) -> list[tuple[float, float]]:
    out: list[tuple[float, float]] = []
    idx = 0
    for ng in n_grid:
        while idx + 1 < len(ts) - 1 and ts[idx + 1] < ng:
            idx += 1
        t0, t1 = ts[idx], ts[idx + 1]
        h = t1 - t0
        if h == 0.0:
            out.append((ys[idx][0], ys[idx][1]))
            continue
        s = (ng - t0) / h
        s2 = s * s
        s3 = s2 * s
        h00 = 2.0 * s3 - 3.0 * s2 + 1.0
        h10 = s3 - 2.0 * s2 + s
        h01 = -2.0 * s3 + 3.0 * s2
        h11 = s3 - s2
        y0, y1 = ys[idx], ys[idx + 1]
        d0, d1 = dys[idx], dys[idx + 1]
        out.append((
            h00 * y0[0] + h10 * h * d0[0] + h01 * y1[0] + h11 * h * d1[0],
            h00 * y0[1] + h10 * h * d0[1] + h01 * y1[1] + h11 * h * d1[1],
        ))
    return out


def solve_lcdm_growth(
    params: BackgroundParams,
    n_grid: Sequence[float],
    a_deep: float = 1e-3,
    rtol: float = 1e-9,
) -> tuple[float, list[GrowthSample]]:
    """Solve flat LCDM linear growth from deep matter domination to N=0.

    Returns ``(f_init, samples_on_n_grid)`` where ``f_init`` is the growing-mode
    slope ``delta'/delta`` at ``n_grid[0]`` and ``delta(n_grid[0]) = 1.0``.
    """
    ni = n_grid[0]
    n_deep = math.log(a_deep)

    def lcdm_terms(n: float) -> tuple[float, float]:
        e2 = (
            params.omega_m * math.exp(-3.0 * n)
            + params.omega_r * math.exp(-4.0 * n)
            + params.omega_l
        )
        omega_m_e = params.omega_m * math.exp(-3.0 * n) / e2
        h_n = -0.5 * (3.0 * params.omega_m * math.exp(-3.0 * n) + 4.0 * params.omega_r * math.exp(-4.0 * n)) / e2
        return omega_m_e, h_n

    def rhs(n: float, y: tuple[float, ...]) -> tuple[float, float]:
        omega_m_e, h_n = lcdm_terms(n)
        return (y[1], -(2.0 + h_n) * y[1] + 1.5 * omega_m_e * y[0])

    # Deep matter domination: delta ~ a_E = exp(N)
    ts_pre, ys_pre, _ = rk45_integrate(
        rhs,
        (n_deep, ni),
        (a_deep, a_deep),
        rtol=rtol,
        atol=1e-12,
        first_step=1e-3,
    )
    f_init = ys_pre[-1][1] / ys_pre[-1][0]

    ts, ys, dys = rk45_integrate(
        rhs,
        (ni, 0.0),
        (1.0, f_init),
        rtol=rtol,
        atol=1e-12,
        first_step=1e-3,
    )
    vals = _hermite_grid_eval(ts, ys, dys, n_grid)
    samples = [
        GrowthSample(
            n=ng,
            z_j=math.exp(-ng) - 1.0,
            delta=d_val,
            delta_p=dp_val,
            f_g=dp_val / d_val,
            geff_gn=1.0,
        )
        for ng, (d_val, dp_val) in zip(n_grid, vals)
    ]
    return f_init, samples


def solve_growth(
    bg: BackgroundResult,
    k_mpc_inv: float,
    mass_def: str = "physical",
    rtol: float = 1e-8,
) -> GrowthCurve:
    """Solve coupled dust linear growth delta_n(N) on a solved background."""
    params = bg.params
    n_grid = [s.n for s in bg.samples]
    ni = n_grid[0]

    f_init, lcdm_samples = solve_lcdm_growth(params, n_grid)

    def rhs(n: float, y: tuple[float, ...]) -> tuple[float, float]:
        sample = bg.eval_at_n(n)
        s_drag = sample.c_factor - 1.0
        g_ratio = geff_over_gn(k_mpc_inv, sample, params, mass_def=mass_def)
        dpp = -(2.0 + sample.h_n + s_drag) * y[1] + 1.5 * sample.omega_m_e * g_ratio * y[0]
        return (y[1], dpp)

    ts, ys, dys = rk45_integrate(
        rhs,
        (ni, 0.0),
        (1.0, f_init),
        rtol=rtol,
        atol=1e-12,
        first_step=1e-3,
    )
    vals = _hermite_grid_eval(ts, ys, dys, n_grid)

    samples = []
    for bg_s, (d_val, dp_val) in zip(bg.samples, vals):
        g_ratio = geff_over_gn(k_mpc_inv, bg_s, params, mass_def=mass_def)
        f_g = dp_val / (bg_s.c_factor * d_val)
        samples.append(
            GrowthSample(
                n=bg_s.n,
                z_j=bg_s.z_j,
                delta=d_val,
                delta_p=dp_val,
                f_g=f_g,
                geff_gn=g_ratio,
            )
        )

    warnings: list[str] = []
    max_drag = max(abs(s.c_factor - 1.0) for s in bg.samples)
    if max_drag >= 0.05:
        warnings.append(f"Large mass-variation drag max|alpha*chi'|={max_drag:.3e} >= 0.05.")
    if any(local_mass_squared(s, params, mass_def=mass_def) < 0.0 for s in bg.samples):
        warnings.append("Tachyonic local mass m_loc^2 < 0 encountered along background.")
    if k_mpc_inv < 10.0 * params.h_ref / 299792.458:
        warnings.append("Wavenumber k is near or below Hubble scale; quasi-static limit may not hold.")

    return GrowthCurve(
        k_mpc_inv=k_mpc_inv,
        mass_def=mass_def,
        samples=tuple(samples),
        lcdm_samples=tuple(lcdm_samples),
        regime_warnings=tuple(warnings),
    )


def solve_growth_spectrum(
    bg: BackgroundResult,
    k_values: Sequence[float] | None = None,
    mass_def: str = "physical",
    rtol: float = 1e-8,
) -> list[GrowthCurve]:
    """Compute growth curves across k in [1e-3, 1e2] Mpc^-1."""
    if k_values is None:
        # 16 log-spaced values from 1e-3 to 1e2 Mpc^-1
        k_values = [10.0 ** (-3.0 + 5.0 * i / 15.0) for i in range(16)]
    return [solve_growth(bg, k, mass_def=mass_def, rtol=rtol) for k in k_values]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--m-over-mpl", type=float, default=1e-4, help="M / M_Pl")
    parser.add_argument("--beta-v", type=float, default=1.0, help="M_Pl * v / M^2")
    parser.add_argument("--a-star", type=float, default=0.25, help="symmetry-breaking scale factor")
    parser.add_argument("--omega-m", type=float, default=0.315, help="reference matter density parameter")
    parser.add_argument("--omega-l", type=float, default=0.685, help="cosmological constant parameter L")
    parser.add_argument("--omega-r", type=float, default=0.0, help="radiation density parameter")
    parser.add_argument("--h-ref", type=float, default=67.4, help="reference H0 in km/s/Mpc")
    parser.add_argument(
        "--mass-def",
        choices=("physical", "auxiliary"),
        default="physical",
        help="local scalar mass definition (fixed physical vs fixed auxiliary density)",
    )
    args = parser.parse_args()

    params = BackgroundParams(
        m_over_mpl=args.m_over_mpl,
        beta_v=args.beta_v,
        a_star=args.a_star,
        omega_m=args.omega_m,
        omega_l=args.omega_l,
        omega_r=args.omega_r,
        h_ref=args.h_ref,
    )
    bg = solve_background(params)
    s0 = bg.samples[-1]
    k_compton = compton_scale_mpc_inv(s0, params, mass_def=args.mass_def)
    m_phys2 = local_mass_squared(s0, params, mass_def="physical")
    m_aux2 = local_mass_squared(s0, params, mass_def="auxiliary")

    print("[DERIVATION] Sub-Hubble quasi-static linear growth of coupled dust delta_n(N)")
    print("[BENCHMARK] Reference cosmology: H_ref=%.4g km/s/Mpc, Omega_m=%.4g, L=%.4g"
          % (params.h_ref, params.omega_m, params.omega_l))
    print(f"Parameters: M/M_Pl={params.m_over_mpl:.3e}, beta_v={params.beta_v:.3g}, "
          f"mass_def={args.mass_def}")
    print(f"Compton scale at z_J=0: a*m_b = {k_compton:.6g} Mpc^-1 "
          f"(m_phys/H_ref={math.sqrt(m_phys2):.4g}, m_aux/H_ref={math.sqrt(m_aux2):.4g})")
    print()
    print(f"{'k [Mpc^-1]':>12s} {'k/(a*m_b)':>11s} {'G_eff/G_N(0)':>13s} "
          f"{'f_g(0,k)':>11s} {'fD/fD_LCDM':>14s} {'regime':>16s}")

    curves = solve_growth_spectrum(bg, mass_def=args.mass_def)
    for curve in curves:
        k = curve.k_mpc_inv
        ratio_k = k / k_compton
        if ratio_k < 0.2:
            regime = "screened (k<<am)"
        elif ratio_k > 5.0:
            regime = "unscreened (k>>am)"
        else:
            regime = "Compton trans."
        print(
            f"{k:12.4e} {ratio_k:11.4e} {curve.geff_gn0:13.8f} "
            f"{curve.f_g0:11.8f} {curve.fd_ratio_0:14.8f} {regime:>16s}"
        )


if __name__ == "__main__":
    main()
