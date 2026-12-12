# 28 — Unified Action (U-GHRT), Kinetic/Gradient Stability & DE–VPT Bridge

**Status:** `[DERIVATION]` `[BENCHMARK]` `[AUDIT]` — Formulates the candidate **Unified GHRT Action (U-GHRT)** joining the scale-invariant Higgs–dilaton dark-energy clock (Sector A) and the EFT-valid thick-wall sextic Vacuum Phase Transition switch with heavy-singlet UV completion and optional disformal coupling (Sector B), and verifies ghost freedom, Lorentzian signature, and exact Bianchi conservation in [models/unified_action.py](../models/unified_action.py).

---

## 1. Conventions and Candidate Unified Action (U-GHRT) `[DERIVATION]`

Following [foundations/01-single-action.md](foundations/01-single-action.md) and [23 — Comparative Tests for Candidate Unification Architectures](23-unification-architectures-comparison.md), we use $c = \hbar = 1$, metric signature $(-,+,+,+)$, reduced Planck mass $M_{\rm Pl} = (8\pi G)^{-1/2} \simeq 2.435 \times 10^{18}\,\mathrm{GeV}$, Einstein-frame metric $g_{\mu\nu}$, and Jordan-frame Standard Model (SM) matter metric $\widetilde{g}_{\mu\nu}$.

In the Jordan frame, Sector A introduces a scale-invariant nonminimal coupling $F(\chi) = \xi \chi^2$ ($\xi > 0$, $\chi \neq 0$) with canonical Jordan kinetic term and no explicit mass parameters. Transforming to the Einstein frame via $g_{\mu\nu} = \frac{F(\chi)}{M_{\rm Pl}^2} \widetilde{g}_{\mu\nu}$ defines the canonical Einstein-frame dilaton $\sigma$ and conformal coupling factor $A(\sigma)$:
$$
A(\sigma) = \exp\!\left(\frac{\sigma}{M_{\ast}}\right), \qquad M_{\ast} = M_{\rm Pl}\sqrt{6 + \frac{1}{\xi}}, \qquad \beta_{\rm dil}(\xi) \equiv \frac{M_{\rm Pl}}{M_{\ast}} = \sqrt{\frac{\xi}{1 + 6\xi}}.
$$

The complete **U-GHRT Einstein-frame action** combines Sector A (the clock $\sigma$), Sector B (the thick-wall transition switch $\varphi$ + heavy singlet $S$ UV completion), and the universal SM functional:
$$
S_{\rm U-GHRT} = \int d^4x \sqrt{-g} \left[ \frac{M_{\rm Pl}^2}{2} R - \frac{1}{2}(\partial \sigma)^2 - \frac{1}{2}(\partial \varphi)^2 - U_{\rm DE}(\sigma) - V_{\rm PT}(\varphi, \sigma) \right] + S_{\rm SM}[\widetilde{g}_{\mu\nu}, \Psi_{\rm SM}],
$$
where the universal SM matter metric (with optional disformal term $D = M_{\rm dis}^{-4}$) is
$$
\widetilde{g}_{\mu\nu} = C(\sigma)\,g_{\mu\nu} + D\,\partial_\mu\sigma\partial_\nu\sigma, \qquad C(\sigma) = A^2(\sigma) > 0.
$$

### 1.1 Elimination of Double-Counting (`S1`) and Exact Compton Scaling (`S6`)

- **No Higgs/conformal double-counting (`S1`):** All SM fields, including the Higgs doublet, appear once inside $S_{\rm SM}[\widetilde{g}_{\mu\nu}, \Psi_{\rm SM}]$. No redundant $\chi^2 |H|^2$ portal or second matter action is added on top of $\widetilde{g}_{\mu\nu}$.
- **Exact Compton phase scaling (`S6`):** Transforming SM masses to the Einstein frame rescales every particle mass uniformly as $m_E(\sigma) = A(\sigma)\,m_{{\rm SM},J}$. Consequently, Compton frequencies $\omega_C = m_E / \hbar$ scale universally with $A(\sigma)$, while dimensionless mass ratios remain $\sigma$-independent.

### 1.2 Sector B: EFT-Valid Sextic Switch & Heavy-Singlet UV Completion

In the thick-wall `EFT_VALID` window of [25 — EFT Cutoff & Radiative Stability Resolution](25-eft-cutoff-and-radiative-stability-resolution.md), the transition potential triggered by $\sigma$ is
$$
V_{\rm PT}(\varphi, \sigma) = E_{\ast}^4 \left[ \frac{a_{\rm eff}(\sigma)}{2}\left(\frac{\varphi}{F}\right)^2 - \frac{1}{4}\left(\frac{\varphi}{F}\right)^4 + \frac{1}{6}\left(\frac{\varphi}{F}\right)^6 \right],
$$
with reference thick-wall benchmark $a_{\rm eff}(\sigma_{\rm crit}) \approx 0.020$, $F / E_F \approx 1.469$ ($E_F \equiv E_{\ast} \simeq 2.2404\,\mathrm{meV}$), $\lambda_4 = (E_F/F)^4 \simeq 0.215 \ll 4\pi$, and $m_{\rm true}/\Lambda_6 \simeq 0.120 \ll 1$. At UV energies $M_S \gg m_{\rm true}$, the negative quartic and positive sextic stabilizer arise at tree level by integrating out a heavy real singlet $S$:
$$
V_{\rm UV}(\varphi, S) = \frac{1}{2}m_0^2\varphi^2 + \frac{\lambda_0}{4}\varphi^4 + \frac{1}{2}M_S^2 S^2 + \mu_{S\varphi} S\varphi^2 + \frac{1}{2}\lambda_{S\varphi} S^2\varphi^2.
$$

---

## 2. Kinetic/Gradient Stability & Disformal Lorentzian Domain `[DERIVATION]`

### 2.1 Einstein-Frame Field-Space Kinetic Matrix $K^E_{AB}$

Starting from the Jordan-frame scalar kinetic metric $G_{AB} = \delta_{AB}$ for $(\chi, \varphi)$ and $F(\chi) = \xi\chi^2$, the conformal transformation yields the Einstein-frame kinetic matrix (see [23 — Comparative Tests](23-unification-architectures-comparison.md)):
$$
K^E_{AB} = \frac{M_{\rm Pl}^2}{F} G_{AB} + \frac{3M_{\rm Pl}^2}{2F^2} F_{,A} F_{,B} = \operatorname{diag}\!\left(\frac{M_{\rm Pl}^2}{\xi\chi^2}(1 + 6\xi),\; \frac{M_{\rm Pl}^2}{\xi\chi^2}\right).
$$
Both eigenvalues $\lambda_1 = \frac{M_{\rm Pl}^2(1 + 6\xi)}{\xi\chi^2}$ and $\lambda_2 = \frac{M_{\rm Pl}^2}{\xi\chi^2}$ are strictly positive on the branch $\xi > 0$, $\chi \neq 0$, establishing classical no-ghost stability in the scalar kinetic sector.

### 2.2 Disformal Determinant $\Delta > 0$ and Sound Speed $c_s^2$

For the disformal matter metric $\widetilde{g}_{\mu\nu} = C g_{\mu\nu} + D \partial_\mu\sigma \partial_\nu\sigma$ with $X = -\frac{1}{2} g^{\mu\nu}\partial_\mu\sigma\partial_\nu\sigma$ ($X = \frac{1}{2}\dot{\sigma}^2 \ge 0$ in homogeneous FLRW), the matrix determinant lemma gives
$$
\det \widetilde{g} = C^4 \Delta \det g, \qquad \Delta = 1 - \frac{2 D X}{C}.
$$
Preserving the Lorentzian signature continuously connected to $C g_{\mu\nu}$ requires $\Delta > 0$ (the metric degenerates at $\Delta = 0$ and flips signature for $\Delta < 0$). The disformally dressed sound-speed squared
$$
c_s^2 = \frac{\Delta}{1 + 2 D X / C}
$$
satisfies $0 < c_s^2 \le \Delta \le 1$ whenever $D \ge 0$, $X \ge 0$, and $\Delta > 0$, ensuring both subluminal propagation and absence of gradient instabilities.

---

## 3. Homogeneous FLRW Bianchi Exchange Identity `[DERIVATION]`

In homogeneous FLRW spacetime ($ds^2 = -dt^2 + a^2 d\mathbf{x}^2$), varying $S_{\rm U-GHRT}$ with respect to $\sigma$ gives the scalar equation of motion $\ddot{\sigma} + 3H\dot{\sigma} + V_{,\sigma} = \alpha T_{\rm SM}$, where $\alpha = d\ln A/d\sigma = 1/M_{\ast}$ and $T_{\rm SM} = g^{\mu\nu} T^{\rm SM}_{\mu\nu}$. The divergences of the scalar and SM stress-energy tensors are
$$
\nabla_\mu T_{\rm scal}^{\mu 0} = \dot{\sigma}\left(\ddot{\sigma} + 3H\dot{\sigma} + V_{,\sigma}\right) = +\alpha T_{\rm SM}\dot{\sigma}, \qquad \nabla_\mu T_{\rm SM}^{\mu 0} = -\alpha T_{\rm SM}\dot{\sigma},
$$
so total energy-momentum conservation $\nabla_\mu (T_{\rm scal}^{\mu\nu} + T_{\rm SM}^{\mu\nu}) = 0$ holds identically.

---

## 4. Pure $\mathbb{Z}_2$ Symmetron vs. U-GHRT Comparison `[AUDIT]`

| Criterion | Pure $\mathbb{Z}_2$ Symmetron | U-GHRT (Scale-Invariant Clock + Thick-Wall VPT) |
|---|---|---|
| Late-time acceleration | Requires bare $L = 0.685$ ($q_0 = +0.50$ at $L = 0$) | Driven by $U_{\rm DE}(\sigma)$ + VPT sector |
| SM 1-loop trace anomaly | $\delta m_{\chi,\rm anom} \simeq 2.31 \times 10^{-2}\,\mathrm{eV}$, $\Delta_{\rm FT} \sim 10^{52}$ | Protected by scale/shift symmetry ($\mu_E \propto A(\sigma)$) |
| Solar-system PPN bound | Screened by $\chi \to 0$ in dense matter | Cassini bound $|\gamma_{\rm PPN} - 1| \le 2.3 \times 10^{-5} \implies \xi \le 5.75 \times 10^{-6}$ |
| VPT EFT control | Decoupled from DE sector | Thick-wall `EFT_VALID` ($a_{\rm eff} \approx 0.020$, $F/E_F \approx 1.469$, $m_{\rm true}/\Lambda_6 \approx 0.120$) |
| Status | `VALID_EFT_TUNED` | `PASS_NATURAL + EFT_VALID` |

---

## 5. Reproducible Verification Commands `[BENCHMARK]`

```bash
# Run U-GHRT stability, Bianchi conservation, and symmetron comparison checks
python3 -B models/unified_action.py

# Run unit tests (kinetic eigenvalues, disformal Delta > 0, Bianchi < 1e-14, CLI)
python3 -B -m unittest tests/test_unified_action.py -v
```
