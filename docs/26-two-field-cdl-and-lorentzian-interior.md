# 26 — Two-Field Gravitational CDL Bounce and Open-FLRW Interior

**Status:** `[DERIVATION]` / `[BENCHMARK]` — Conditional numerical solver for the coupled two-field $(\chi, \varphi, b)$ gravitational $O(4)$ Coleman–De Luccia bounce ($V_F = 0 \to \text{AdS}$) and Lorentzian $k=-1$ open-FLRW interior continuation in pure Python stdlib ([models/two_field_cdl.py](../models/two_field_cdl.py)).

---

## 1. Coupled Two-Field System & Dimensionless Conventions

Following [17 — Two-field Coleman–De Luccia bounce](17-gravitational-two-field-bounce.md), define dimensionless fields $x = \varphi/F$, $u = \chi/F$, radial coordinate $r = E_F^2 \xi / F$, Euclidean scale factor $\hat b = E_F^2 b / F$, and gravitational strength $\epsilon_g = F^2/(3 M_{\rm Pl}^2)$:

$$
W(x,u) = \frac{a_{\rm eff}(u)}{2}x^2 - \frac{1}{4}x^4 + \frac{1}{6}x^6 + w_0 + \frac{1}{2}\tilde m_\chi^2(u - u_F)^2 + \frac{1}{4}\tilde\lambda_\chi(u - u_F)^4,
\qquad a_{\rm eff}(u) = a_{\rm high} - \kappa u^2.
$$

The coupled $O(4)$ Euclidean equations are:

$$
x'' + 3\frac{\hat b'}{\hat b}x' = W_{,x}, \qquad
u'' + 3\frac{\hat b'}{\hat b}u' = W_{,u}, \qquad
\hat b'' = -\epsilon_g \hat b \left(x'^2 + u'^2 + W\right),
$$

with regular pole boundary conditions $x'(0) = u'(0) = 0$, $\hat b(0) = 0$, $\hat b'(0) = 1$, and asymptotic Minkowski false vacuum $(x, u) \to (0, u_F)$ ($w_0 = 0$). At $r = 0$, regularity gives $4\Phi''(0) = W_{,\Phi}(x_0, u_0)$.

## 2. Numerical Method & Nodal Guard

`solve_two_field_cdl` in [models/two_field_cdl.py](../models/two_field_cdl.py) uses:
1. **Nodeless 1D seed:** Numerical 1-field CDL shooting at $a_{\rm eff}(u_F)$ (`kappa = 0`) joined to its decaying Yukawa tail.
2. **Homotopy continuation in $\kappa$:** Steps from $\kappa = 0$ to `params.kappa` while holding $a_{\rm eff}(u_F)$ fixed, solving the coupled scalar system via damped Newton–Raphson with a $2\times 2$ block-tridiagonal Thomas solver and updating $\hat b(r)$ with regular Taylor start $\hat b(h) = h - \frac{1}{6}\epsilon_g W_0 h^3$.
3. **Nodal filter.** Rejects any branch that crosses zero (`x0 <= 0` or `min(x) < -1e-8`), excluding sign-changing branches. This does not count negative fluctuation modes.
4. **Cancellation-free action & constraint check:** Evaluates the boundary-matched Euclidean action difference free of $1/\epsilon_g$ cancellation and tracks the Friedmann constraint residual $|\hat b'^2 - 1 - \epsilon_g \hat b^2(\frac12(x'^2+u'^2) - W)|$.

## 3. Lorentzian Open-FLRW Interior Continuation (`docs/19`)

Given regular pole data $(x_0, u_0)$ from the CDL bounce, `evolve_open_flrw` applies the regular Taylor series of [19 — Lorentzian continuation](19-daughter-region-continuation.md) at $t_{\rm start} \ll 1$:

$$
a(t) = t + \frac{\epsilon_g W_0}{6}t^3, \qquad
x(t) = x_0 - \frac{W_{,x}(x_0,u_0)}{8}t^2, \qquad
u(t) = u_0 - \frac{W_{,u}(x_0,u_0)}{8}t^2,
$$

and integrates the coupled $k = -1$ Einstein–Klein–Gordon equations with RK4 while monitoring the open Hamiltonian constraint:

$$
\mathcal{C}_{\rm FLRW}(t) = \left(\frac{\dot a}{a}\right)^2 - \frac{1}{a^2} - \epsilon_g\left[\frac{1}{2}(\dot x^2 + \dot u^2) + W(x,u)\right].
$$

## 4. Verified Benchmarks (`tests/test_two_field_cdl.py`)

| Test Case | Outcome / Value | Residual / Agreement |
| :--- | :--- | :--- |
| Decoupled limit ($\kappa=0, a=0.05, \epsilon_g=0.01$) | $B/(F/E_F)^4 = 118.23$ (`u_excursion = 0`) | Matches 1D `cdl_bounce` to $< 5\times 10^{-4}$; `constr_res < 10^{-6}` |
| Coupled bounce ($a_{\rm high}=0.055, \kappa=0.02, u_F=0.5, \epsilon_g=0.005$) | $B/(F/E_F)^4 = 117.791$, $u_0 = 0.523078$ | $\chi$ rolls dynamically ($\max\lvert u-u_F\rvert = 2.31\times10^{-2}$), `field_res < 5e-10` |
| Constant $w_0 = 0.25 > 0$ open-FLRW | `ACCELERATING_AT_END` | Matches exact $H_0^{-1}\sinh(H_0 t)$ to $< 10^{-8}$; `constr_res < 10^{-10}` |
| AdS interior ($W < 0$, $\epsilon_g = 0.05$) | `TURNAROUND` | $\dot a \to 0$ expansion stops with `constr_res < 10^{-8}` |

## 5. Thin-wall initialization and control of the exterior

The previous default command at $a_{\rm high}=0.18$, $\kappa=0.02$, $u_F=0.5$ and $\epsilon_g=0.005$ returned a negative coefficient near $-1.905\times10^6$ with a wall at $115.72$ on a domain of length 120. The small field residual was misleading. The seed code had subtracted an extremely small central displacement from the true-vacuum value, rounded it away and restarted the integration there. It could then converge to a profile pinned to the outer boundary.

The [one-field solver](../models/cdl_bounce.py) now replays the accepted shot in the displacement variable, preserving its factorized force. The seed wall lies at $54.7192$ before the coupling is turned on. The coupled solver uses 12 continuation intervals by default. It checks central energy, positive action, the Hamiltonian residual and a boundary derivative diagnostic. In a linear asymptotic region, a mode of mass $m$ falls as $r^{-3/2}e^{-mr}$ and its tail action scales as $\pi^2 b^3 m q^2$. Dirichlet values vanish exactly at the box edge, so use the slope scale $|q'|/m$ there. With $\mathcal B=B/(F/E_F)^4$ this gives the indicator

$$
I_{\rm tail}=\frac{\pi^2 b_{\rm end}^3}{\mathcal B}
\left[\frac{(x'_{\rm end})^2}{\sqrt{a_{\rm eff}(u_F)}}+
\frac{(u'_{\rm end})^2}{\sqrt{\tilde m_\chi^2}}\right].
$$

The cut $I_{\rm tail}<10^{-4}$ is an operational screen. A finite Dirichlet boundary also reflects the solution, so this is not a certified error estimate. Check radius and step size independently.

| $r_{\max}$ | $h$ | $\mathcal B$ | $R_{50,x}$ | Maximum constraint error |
|---:|---:|---:|---:|---:|
| 120 | 0.0500 | 65075.96 | 53.1692 | 1.92e−5 |
| 100 | 0.0500 | 65075.96 | 53.1692 | 1.92e−5 |
| 100 | 0.0250 | 65083.79 | 53.1695 | 4.80e−6 |
| 100 | 0.0125 | 65085.8 | 53.1696 | 1.20e−6 |

The changes fall by approximately a factor of four on each mesh halving, consistent with the second-order spatial differences. The default coarse-grid coefficient is useful for regression. The order-ten change in the coefficient could still be significant in an exponent. This example uses $a_{\rm eff}(u_F)=0.175$, distinct from the $a=0.180$ flat benchmark in [25](25-eft-cutoff-and-radiative-stability-resolution.md).

## 6. Reproduction & Remaining Scope

```bash
python3 -B models/two_field_cdl.py
for step in 0.05 0.025 0.0125
do
  python3 -B models/two_field_cdl.py --h "$step" --r-max 100
done
python3 -B models/two_field_cdl.py --a-high 0.055 --kappa 0.02 --u-f 0.5 --eps-g 0.005 --r-max 45
python3 -B -m unittest discover -s tests -p test_two_field_cdl.py -v
```

[The compact branch](32-compact-cdl-and-continuation.md) solves for the pole separation dynamically at positive parent energy. In both solvers `ACCELERATING_AT_END` labels the final integration point. `TURNAROUND` stops at the loss of expansion. Neither flag predicts the subsequent global history. The coupled scalar–metric determinant is open.
