#!/usr/bin/env python3
"""Flat FLRW Einstein-frame symmetron background solver (100% Python stdlib).

Implements the homogeneous background equations from
``docs/ghrt-aspects-4-5-6-derivations.md`` (section 6) for the symmetron
potential

    U(chi) = 3 M_Pl^2 H_ref^2 L + (lambda / 4) (chi^2 - v^2)^2

with conformal coupling A(chi) = exp(chi^2 / (2 M^2)) and optional radiation
Omega_{r,0}. Tracks the post-symmetry-breaking adiabatic residual
y = u - sqrt(1 - d), d = (a_* / a_E)^3, with adaptive Dormand-Prince RK45 in
N = ln(a_E) and Brent root-finding for the adiabatic initial condition
y''(N_i) = 0.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
import math
from typing import Callable, Sequence


@dataclass(frozen=True)
class BackgroundParams:
    """Parameters for the flat FLRW symmetron background."""

    m_over_mpl: float = 1e-4
    beta_v: float = 1.0
    a_star: float = 0.25
    omega_m: float = 0.315
    omega_l: float = 0.685
    omega_r: float = 0.0
    h_ref: float = 67.4
    a_init: float = 0.32
    y_pert: float = 0.0

    def __post_init__(self) -> None:
        if self.m_over_mpl <= 0.0 or not math.isfinite(self.m_over_mpl):
            raise ValueError("m_over_mpl must be positive and finite")
        if not math.isfinite(self.beta_v) or self.beta_v < 0.0:
            raise ValueError("beta_v must be finite and non-negative")
        if self.a_star <= 0.0 or not math.isfinite(self.a_star):
            raise ValueError("a_star must be positive and finite")
        if self.a_init <= self.a_star or self.a_init >= 1.0:
            raise ValueError("require a_star < a_init < 1.0")
        if self.omega_m < 0.0 or self.omega_r < 0.0 or self.omega_l < 0.0:
            raise ValueError("density parameters must be non-negative")
        if self.h_ref <= 0.0 or not math.isfinite(self.h_ref):
            raise ValueError("h_ref must be positive and finite")

    @property
    def v_over_mpl(self) -> float:
        return self.beta_v * self.m_over_mpl * self.m_over_mpl

    @property
    def b(self) -> float:
        bm = self.beta_v * self.m_over_mpl
        return bm * bm

    @property
    def mu2_over_href2(self) -> float:
        return 3.0 * self.omega_m / (self.a_star ** 3 * self.m_over_mpl ** 2)


@dataclass(frozen=True)
class BackgroundSample:
    """Background state and Jordan-frame observables at a single N = ln(a_E)."""

    n: float
    a_e: float
    z_j: float
    u: float
    w: float
    acc: float
    y_res: float
    y_res_p: float
    a_conf: float
    c_factor: float
    e_hubble: float
    h_n: float
    w_eff_e: float
    h_j: float
    q_j: float
    omega_m_e: float
    omega_r_e: float
    beta_eff: float


def brentq(
    func: Callable[[float], float],
    a: float,
    b: float,
    xtol: float = 1e-15,
    rtol: float = 1e-15,
    maxiter: int = 200,
) -> float:
    """Find a root of ``func`` in [a, b] using Brent's method."""
    fa = func(a)
    if fa == 0.0:
        return a
    fb = func(b)
    if fb == 0.0:
        return b
    if fa * fb > 0.0:
        raise ValueError(f"Root not bracketed: f({a})={fa}, f({b})={fb}")

    c = a
    fc = fa
    d = b - a
    e = d

    for _ in range(maxiter):
        if fb * fc > 0.0:
            c = a
            fc = fa
            d = b - a
            e = d
        if abs(fc) < abs(fb):
            a, b, c = b, c, b
            fa, fb, fc = fb, fc, fb

        tol = 2.0 * rtol * abs(b) + 0.5 * xtol
        m = 0.5 * (c - b)
        if abs(m) <= tol or fb == 0.0:
            return b

        if abs(e) >= tol and abs(fa) > abs(fb):
            s = fb / fa
            if a == c:
                p = 2.0 * m * s
                q = 1.0 - s
            else:
                q = fa / fc
                r = fb / fc
                p = s * (2.0 * m * q * (q - r) - (b - a) * (r - 1.0))
                q = (q - 1.0) * (r - 1.0) * (s - 1.0)
            if p > 0.0:
                q = -q
            else:
                p = -p
            if 2.0 * p < min(3.0 * m * q - abs(tol * q), abs(e * q)):
                e = d
                d = p / q
            else:
                d = m
                e = d
        else:
            d = m
            e = d

        a = b
        fa = fb
        b += d if abs(d) > tol else math.copysign(tol, m)
        fb = func(b)

    return b


# Dormand-Prince 5(4) Butcher tableau
_DP_C2 = 1.0 / 5.0
_DP_C3 = 3.0 / 10.0
_DP_C4 = 4.0 / 5.0
_DP_C5 = 8.0 / 9.0

_DP_A21 = 1.0 / 5.0
_DP_A31 = 3.0 / 40.0
_DP_A32 = 9.0 / 40.0
_DP_A41 = 44.0 / 45.0
_DP_A42 = -56.0 / 15.0
_DP_A43 = 32.0 / 9.0
_DP_A51 = 19372.0 / 6561.0
_DP_A52 = -25360.0 / 2187.0
_DP_A53 = 64448.0 / 6561.0
_DP_A54 = -212.0 / 729.0
_DP_A61 = 9017.0 / 3168.0
_DP_A62 = -355.0 / 33.0
_DP_A63 = 46732.0 / 5247.0
_DP_A64 = 49.0 / 176.0
_DP_A65 = -5103.0 / 18656.0

_DP_B1 = 35.0 / 384.0
_DP_B3 = 500.0 / 1113.0
_DP_B4 = 125.0 / 192.0
_DP_B5 = -2187.0 / 6784.0
_DP_B6 = 11.0 / 84.0

# 5th - 4th order error coefficients
_DP_E1 = 71.0 / 57600.0
_DP_E3 = -71.0 / 16695.0
_DP_E4 = 71.0 / 1920.0
_DP_E5 = -17253.0 / 339200.0
_DP_E6 = 22.0 / 525.0
_DP_E7 = -1.0 / 40.0


def rk45_integrate(
    rhs: Callable[[float, tuple[float, ...]], tuple[float, ...]],
    t_span: tuple[float, float],
    y0: Sequence[float],
    rtol: float = 1e-7,
    atol: Sequence[float] | float = 1e-10,
    first_step: float | None = None,
    max_step: float = math.inf,
    max_steps: int = 2_000_000,
) -> tuple[list[float], list[tuple[float, ...]], list[tuple[float, ...]]]:
    """Adaptive Dormand-Prince RK45 integrator with FSAL.

    Returns ``(ts, ys, dys)`` at every accepted step, suitable for cubic
    Hermite interpolation.
    """
    t0, t1 = float(t_span[0]), float(t_span[1])
    if t1 <= t0:
        raise ValueError("rk45_integrate requires t1 > t0")
    dim = len(y0)
    if isinstance(atol, (int, float)):
        atol_vec = (float(atol),) * dim
    else:
        atol_vec = tuple(float(a) for a in atol)

    t = t0
    y = tuple(float(v) for v in y0)
    k1 = rhs(t, y)

    ts = [t]
    ys = [y]
    dys = [k1]

    if first_step is None:
        h = min(1e-4, 0.01 * (t1 - t0), max_step)
    else:
        h = min(float(first_step), t1 - t0, max_step)

    min_step = 1e-14 * max(1.0, abs(t0), abs(t1))

    for _ in range(max_steps):
        if t >= t1:
            break
        if t + h > t1:
            h = t1 - t
        if h < min_step:
            raise RuntimeError(f"Step size underflow at t={t}")

        try:
            y2 = tuple(y[i] + h * _DP_A21 * k1[i] for i in range(dim))
            k2 = rhs(t + _DP_C2 * h, y2)

            y3 = tuple(y[i] + h * (_DP_A31 * k1[i] + _DP_A32 * k2[i]) for i in range(dim))
            k3 = rhs(t + _DP_C3 * h, y3)

            y4 = tuple(
                y[i] + h * (_DP_A41 * k1[i] + _DP_A42 * k2[i] + _DP_A43 * k3[i])
                for i in range(dim)
            )
            k4 = rhs(t + _DP_C4 * h, y4)

            y5 = tuple(
                y[i]
                + h * (_DP_A51 * k1[i] + _DP_A52 * k2[i] + _DP_A53 * k3[i] + _DP_A54 * k4[i])
                for i in range(dim)
            )
            k5 = rhs(t + _DP_C5 * h, y5)

            y6 = tuple(
                y[i]
                + h
                * (
                    _DP_A61 * k1[i]
                    + _DP_A62 * k2[i]
                    + _DP_A63 * k3[i]
                    + _DP_A64 * k4[i]
                    + _DP_A65 * k5[i]
                )
                for i in range(dim)
            )
            k6 = rhs(t + h, y6)

            y_new = tuple(
                y[i]
                + h
                * (
                    _DP_B1 * k1[i]
                    + _DP_B3 * k3[i]
                    + _DP_B4 * k4[i]
                    + _DP_B5 * k5[i]
                    + _DP_B6 * k6[i]
                )
                for i in range(dim)
            )
            k7 = rhs(t + h, y_new)
        except ValueError:
            h *= 0.25
            continue

        err_sq = 0.0
        for i in range(dim):
            err_i = h * (
                _DP_E1 * k1[i]
                + _DP_E3 * k3[i]
                + _DP_E4 * k4[i]
                + _DP_E5 * k5[i]
                + _DP_E6 * k6[i]
                + _DP_E7 * k7[i]
            )
            scale_i = atol_vec[i] + rtol * max(abs(y[i]), abs(y_new[i]))
            ratio = err_i / scale_i
            err_sq += ratio * ratio
        err = math.sqrt(err_sq / dim)

        if not math.isfinite(err):
            h *= 0.25
            continue

        if err <= 1.0:
            t = t + h
            y = y_new
            k1 = k7  # FSAL
            ts.append(t)
            ys.append(y)
            dys.append(k1)
            if err == 0.0:
                factor = 5.0
            else:
                factor = min(5.0, max(0.2, 0.9 * err ** (-0.2)))
            h = min(max_step, h * factor)
        else:
            factor = max(0.1, min(0.5, 0.9 * err ** (-0.25)))
            h *= factor
    else:
        raise RuntimeError(f"rk45_integrate exceeded {max_steps} steps")

    return ts, ys, dys


def _hermite_eval(
    t: float,
    t0: float,
    t1: float,
    y0: tuple[float, ...],
    y1: tuple[float, ...],
    dy0: tuple[float, ...],
    dy1: tuple[float, ...],
) -> tuple[float, ...]:
    """Cubic Hermite interpolation on [t0, t1]."""
    h = t1 - t0
    if h == 0.0:
        return y0
    s = (t - t0) / h
    s2 = s * s
    s3 = s2 * s
    h00 = 2.0 * s3 - 3.0 * s2 + 1.0
    h10 = s3 - 2.0 * s2 + s
    h01 = -2.0 * s3 + 3.0 * s2
    h11 = s3 - s2
    return tuple(
        h00 * y0[i] + h10 * h * dy0[i] + h01 * y1[i] + h11 * h * dy1[i]
        for i in range(len(y0))
    )


def _eval_terms(
    params: BackgroundParams, n: float, y_res: float, y_res_p: float
) -> tuple[float, float, float, float, float, float, float, float, float, float]:
    """Evaluate background quantities at N from residual state (y_res, y_res_p)."""
    d = (params.a_star ** 3) * math.exp(-3.0 * n)
    if d >= 1.0:
        raise ValueError(f"a_E <= a_* at N={n}")
    g = math.sqrt(1.0 - d)
    gp = 1.5 * d / g
    gpp = -3.0 * gp - (gp * gp) / g

    u = g + y_res
    w = gp + y_res_p
    b = params.b
    p = params.v_over_mpl
    mu2 = params.mu2_over_href2

    a_conf = math.exp(0.5 * b * u * u)
    matter = 3.0 * params.omega_m * math.exp(-3.0 * n) * a_conf
    rad = 3.0 * params.omega_r * math.exp(-4.0 * n)
    one_minus_u2 = 1.0 - u * u
    pot = 3.0 * params.omega_l + 0.25 * mu2 * p * p * one_minus_u2 * one_minus_u2

    pw = p * w
    denom = 3.0 - 0.5 * pw * pw
    if denom <= 0.0:
        raise ValueError("Kinetic energy exceeds Friedmann bound")
    e2 = (matter + rad + pot) / denom
    h_n = -0.5 * ((matter + (4.0 / 3.0) * rad) / e2 + pw * pw)

    # u^2 - 1 + d*A = y*(2*g + y) + d*expm1(0.5*b*u^2) avoids cancellation
    force = u * (y_res * (2.0 * g + y_res) + d * math.expm1(0.5 * b * u * u))
    acc = -(3.0 + h_n) * w - (mu2 / e2) * force
    return u, w, acc, e2, h_n, a_conf, gpp, matter, rad, d


def _build_sample(
    params: BackgroundParams,
    n: float,
    y_res: float,
    y_res_p: float,
    a0: float,
) -> BackgroundSample:
    u, w, acc, e2, h_n, a_conf, _, matter, rad, _ = _eval_terms(
        params, n, y_res, y_res_p
    )
    b = params.b
    s = b * u * w
    c_factor = 1.0 + s
    c_prime = b * (w * w + u * acc)
    e_hubble = math.sqrt(e2)
    z_j = a0 / (a_conf * math.exp(n)) - 1.0
    h_j = params.h_ref * e_hubble * c_factor / a_conf
    k_j = (h_n - s + c_prime / c_factor) / c_factor
    q_j = -1.0 - k_j
    w_eff_e = -1.0 - (2.0 / 3.0) * h_n
    omega_m_e = matter / (3.0 * e2)
    omega_r_e = rad / (3.0 * e2)
    beta_eff = params.beta_v * u
    return BackgroundSample(
        n=n,
        a_e=math.exp(n),
        z_j=z_j,
        u=u,
        w=w,
        acc=acc,
        y_res=y_res,
        y_res_p=y_res_p,
        a_conf=a_conf,
        c_factor=c_factor,
        e_hubble=e_hubble,
        h_n=h_n,
        w_eff_e=w_eff_e,
        h_j=h_j,
        q_j=q_j,
        omega_m_e=omega_m_e,
        omega_r_e=omega_r_e,
        beta_eff=beta_eff,
    )


@dataclass(frozen=True)
class BackgroundResult:
    """Solved Einstein-frame and Jordan-frame cosmological background."""

    params: BackgroundParams
    samples: tuple[BackgroundSample, ...]
    n_steps: int
    y0_init: float
    _ts: tuple[float, ...]
    _ys: tuple[tuple[float, float], ...]
    _dys: tuple[tuple[float, float], ...]

    @property
    def u_bg(self) -> float:
        return self.samples[-1].u

    @property
    def h_j0(self) -> float:
        return self.samples[-1].h_j

    @property
    def q_j0(self) -> float:
        return self.samples[-1].q_j

    @property
    def a0(self) -> float:
        return self.samples[-1].a_conf

    @property
    def min_c(self) -> float:
        return min(s.c_factor for s in self.samples)

    def eval_at_n(self, n: float) -> BackgroundSample:
        """Evaluate background observables at any N in [N_i, 0]."""
        ts = self._ts
        if n < ts[0] - 1e-12 or n > ts[-1] + 1e-12:
            raise ValueError(f"N={n} outside solved range [{ts[0]}, {ts[-1]}]")
        n_clamped = min(max(n, ts[0]), ts[-1])
        # Binary search for interval [ts[lo], ts[lo + 1]]
        lo, hi = 0, len(ts) - 1
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if ts[mid] <= n_clamped:
                lo = mid
            else:
                hi = mid
        y_interp = _hermite_eval(
            n_clamped, ts[lo], ts[hi], self._ys[lo], self._ys[hi], self._dys[lo], self._dys[hi]
        )
        return _build_sample(self.params, n_clamped, y_interp[0], y_interp[1], self.a0)


def solve_background(
    params: BackgroundParams | None = None,
    rtol: float = 1e-7,
    atol: tuple[float, float] = (1e-16, 1e-12),
    n_output: int = 401,
) -> BackgroundResult:
    """Integrate the flat FLRW symmetron background from a_init to a_E = 1."""
    if params is None:
        params = BackgroundParams()
    ni = math.log(params.a_init)

    def rhs(n: float, state: tuple[float, ...]) -> tuple[float, float]:
        _, _, acc, _, _, _, gpp, _, _, _ = _eval_terms(params, n, state[0], state[1])
        return (state[1], acc - gpp)

    # Find adiabatic initial condition y''(N_i) = 0 with y'(N_i) = 0 (adaptive bracket)
    def ic_res(p: float) -> float:
        return rhs(ni, (p, 0.0))[1]

    d_init = (params.a_star / params.a_init) ** 3
    g_init = math.sqrt(1.0 - d_init)
    lo_b, hi_b = -1e-2, 1e-2
    for span in (1e-2, 5e-2, 2e-1, 5e-1):
        lo_try = max(-g_init + 1e-6, -span)
        hi_try = min(1.5, span)
        if ic_res(lo_try) * ic_res(hi_try) <= 0.0:
            lo_b, hi_b = lo_try, hi_try
            break

    y0_init = brentq(
        ic_res,
        lo_b,
        hi_b,
        xtol=1e-16,
        rtol=1e-15,
    )

    omega_est = math.sqrt(params.mu2_over_href2)
    first_step = min(1e-5, 0.25 / max(1.0, omega_est))
    max_step = min(0.005, 1.5 / max(1.0, omega_est))

    ts, ys, dys = rk45_integrate(
        rhs,
        (ni, 0.0),
        (y0_init + params.y_pert, 0.0),
        rtol=rtol,
        atol=atol,
        first_step=first_step,
        max_step=max_step,
    )

    a0 = math.exp(
        0.5 * params.b * (math.sqrt(1.0 - params.a_star ** 3) + ys[-1][0]) ** 2
    )

    # Sample uniformly in N from ni to 0.0
    n_grid = [ni + (0.0 - ni) * i / (n_output - 1) for i in range(n_output)]
    samples = []
    idx = 0
    for ng in n_grid:
        while idx + 1 < len(ts) - 1 and ts[idx + 1] < ng:
            idx += 1
        y_val = _hermite_eval(ng, ts[idx], ts[idx + 1], ys[idx], ys[idx + 1], dys[idx], dys[idx + 1])
        samples.append(_build_sample(params, ng, y_val[0], y_val[1], a0))

    return BackgroundResult(
        params=params,
        samples=tuple(samples),
        n_steps=len(ts) - 1,
        y0_init=y0_init,
        _ts=tuple(ts),
        _ys=tuple((y[0], y[1]) for y in ys),
        _dys=tuple((dy[0], dy[1]) for dy in dys),
    )


def solve_lcdm(
    z_j: float,
    omega_m: float = 0.315,
    omega_l: float = 0.685,
    omega_r: float = 0.0,
    h_ref: float = 67.4,
) -> float:
    """Reference flat LCDM Hubble rate H(z) in km/s/Mpc."""
    zp1 = 1.0 + z_j
    return h_ref * math.sqrt(omega_m * zp1 ** 3 + omega_r * zp1 ** 4 + omega_l)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--m-over-mpl", type=float, default=1e-4, help="M / M_Pl")
    parser.add_argument("--beta-v", type=float, default=1.0, help="M_Pl * v / M^2")
    parser.add_argument("--a-star", type=float, default=0.25, help="symmetry-breaking scale factor")
    parser.add_argument("--omega-m", type=float, default=0.315, help="reference matter density parameter")
    parser.add_argument("--omega-l", type=float, default=0.685, help="cosmological constant parameter L")
    parser.add_argument("--omega-r", type=float, default=0.0, help="radiation density parameter")
    parser.add_argument("--h-ref", type=float, default=67.4, help="reference H0 in km/s/Mpc")
    parser.add_argument("--rtol", type=float, default=1e-7, help="RK45 relative tolerance")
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
    res = solve_background(params, rtol=args.rtol)

    print("[DERIVATION] Flat FLRW Einstein-frame symmetron background -> Jordan-frame observables")
    print("[BENCHMARK] Reference cosmology: H_ref=%.4g km/s/Mpc, Omega_m=%.4g, L=%.4g, Omega_r=%.4g"
          % (params.h_ref, params.omega_m, params.omega_l, params.omega_r))
    print(f"Parameters: M/M_Pl={params.m_over_mpl:.3e}, beta_v={params.beta_v:.3g}, "
          f"a_*={params.a_star:.3g}, mu/H_ref={math.sqrt(params.mu2_over_href2):.6g}")
    print(f"Solver: RK45 steps={res.n_steps}, y0_init={res.y0_init:.6e}, min(C)={res.min_c:.8f}")
    print(f"Today (N=0): u_bg={res.u_bg:.12f}, H_J0={res.h_j0:.10f} km/s/Mpc, q_J0={res.q_j0:.10f}")
    print()
    print(f"{'z_J':>8s} {'a_E':>8s} {'u=chi/v':>12s} {'H_J[km/s/Mpc]':>15s} "
          f"{'H_J/H_LCDM-1':>14s} {'q_J':>10s} {'w_eff,E':>10s} {'C':>12s}")

    # Select ~12 representative rows from z_J(a_init) down to 0
    indices = sorted(set(
        [0] + [int(i * (len(res.samples) - 1) / 10) for i in range(1, 10)] + [len(res.samples) - 1]
    ))
    for idx in indices:
        s = res.samples[idx]
        h_lcdm = solve_lcdm(s.z_j, params.omega_m, params.omega_l, params.omega_r, params.h_ref)
        rel = s.h_j / h_lcdm - 1.0
        print(
            f"{s.z_j:8.4f} {s.a_e:8.4f} {s.u:12.8f} {s.h_j:15.8f} "
            f"{rel:14.6e} {s.q_j:10.6f} {s.w_eff_e:10.6f} {s.c_factor:12.8f}"
        )


if __name__ == "__main__":
    main()
