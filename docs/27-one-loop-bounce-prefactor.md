# 27 — 1-Loop $O(4)$ Fluctuation Determinant and Prefactor $\mathcal{A}$

**Status:** `[DERIVATION]` / `[BENCHMARK]` — Pure-stdlib 1-loop Gelfand–Yaglom multipole determinant for the flat-space $O(4)$ sextic bounce ([models/vpt_prefactor.py](../models/vpt_prefactor.py)), replacing the assumed placeholder $\mathcal{A} = E_{\ast}^4$ in [models/vpt_nucleation.py](../models/vpt_nucleation.py).

---

## 1. Radial Gelfand–Yaglom Multipole System in $d=4$

Expanding fluctuations around the flat $O(4)$ bounce $y_b(r)$ ($r = E_{\ast}^2 R / f$, $m = \sqrt{a}$) in $S^3$ hyperspherical harmonics $\ell = 0, 1, 2, \dots$ with degeneracy $(\ell+1)^2$, the dimensionless ratio $R_\ell(r) = \psi_\ell(r)/\psi_\ell^{\rm FV}(r)$ obeys:

$$
R_\ell'' + \left[\frac{3 + 2\ell}{r} + 2m\frac{I_{\ell+2}(mr)}{I_{\ell+1}(mr)}\right]R_\ell' = \left[W''(y_b(r);a) - a\right]R_\ell,
\qquad R_\ell(0)=1,\quad R_\ell'(0)=0.
$$

- **$\ell = 0$ (degeneracy 1):** Exhibits a single negative mode ($R_0(\infty) < 0$), confirming the semiclassical decay saddle.
- **$\ell = 1$ (degeneracy 4):** Captures the 4 translational zero modes ($R_1(\infty) \to 0$); the zero-mode-removed determinant factor $\det'_1/\det_1$ is extracted via $dR_1/d\lambda|_{\lambda=0}$ paired with the collective-coordinate Jacobian $(B/(2\pi))^2$.
- **$\ell \ge 2$:** All multipoles remain positive ($R_\ell(\infty) > 0$). First-order and second-order $\overline{\text{MS}}$ Born/Dunne–Min UV subtractions at $\mu = m_{\rm FV}$ render the partial-wave sum convergent.

## 2. Verified Numerical Results (`L_max = 24, h = 0.05`)

| $a$ | $C(a)$ | $R_0(\infty)$ | $\lvert R_1(\infty)\rvert$ | $\mathcal{D}_{\rm ren}$ | $\mathcal{A}_{\rm 1-loop}/E_{\ast}^4$ | Recalibrated $f$ [meV] |
|---:|---:|---:|---:|---:|---:|---:|
| $0.020$ | $61.3386$ | $-0.4416$ | $1.47\times 10^{-5}$ | $7.139\times 10^{-4}$ | $3.157\times 10^{-1}$ | $3.2881$ |
| $0.050$ | $117.7830$ | $-1.088$ | $9.24\times 10^{-5}$ | $1.134\times 10^{-6}$ | $9.431\times 10^{-4}$ | $2.7788$ |

At $a = 0.050$, the computed 1-loop prefactor $\mathcal{A}_{\rm 1-loop}$ is $\sim 10^3\times$ smaller than the placeholder $E_{\ast}^4$, while $f$ shifts by $< 1\%$ and remains inside the `EFT_VALID` thick-wall window of [25 — EFT Cutoff & Radiative Stability Resolution](25-eft-cutoff-and-radiative-stability-resolution.md).

## 3. Reproduction & Remaining Scope

```bash
python3 -B models/vpt_prefactor.py --values 0.02 0.05
python3 -B -m unittest tests/test_vpt_prefactor.py -v
```

**Open items:** The curved-space scalar–metric fluctuation determinant around a gravitational CDL bounce (including the two-field $(\chi,\varphi)$ coupled operator) remains open.
