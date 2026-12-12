# 25 — EFT Cutoff & Radiative Stability Resolution

**Status:** `[AUDIT]` / `[DERIVATION]` — Resolves the P0 Effective Field Theory (EFT) cutoff breakdown in the sextic Vacuum Phase Transition (VPT) benchmark and the Standard Model (SM) 1-loop radiative naturalness failure of the $\mathbb{Z}_2$ symmetron, identifying the EFT-valid thick-wall VPT window, a renormalizable heavy-singlet UV completion, and two symmetry-protected natural architectures (`PASS_NATURAL`).

---

## 1. Sextic VPT EFT Cutoff & Thick-Wall Resolution `[DERIVATION]` `[BENCHMARK]` `[AUDIT]`

### 1.1 Sextic VPT Potential and EFT Cutoff $\Lambda_6$ `[DERIVATION]`

In the single-field GHRT-VPT sector ([12 — VPT Model and Calculations](12-vpt-model-and-calculations.md)), the dimensionless field $y = \varphi / f$ evolves in the potential
$$
V(\varphi) = E_{\ast}^4 W\!\left(\frac{\varphi}{f}\right), \qquad W(y) = \frac{a}{2}y^2 - \frac{1}{4}y^4 + \frac{1}{6}y^6,
$$
where $E_{\ast} \simeq 2.2404\,\mathrm{meV}$ is the dark-energy scale ($E_{\ast}^4 = \Omega_\Lambda \rho_{\rm crit}$) and $0 < a < 3/16$ ensures a metastable false vacuum at $y = 0$ and a deeper true vacuum at $y_{\rm true}^2 = \frac{1 + \sqrt{1 - 4a}}{2}$. Expanding in $\varphi$:
$$
V(\varphi) = \frac{1}{2}m_{\rm false}^2\varphi^2 - \frac{\lambda_4}{4}\varphi^4 + \frac{\varphi^6}{\Lambda_6^2},
$$
from which we read off the false-vacuum mass, dimensionless quartic coupling, and dimension-6 EFT cutoff $\Lambda_6$:
$$
m_{\rm false} = \sqrt{a}\,\frac{E_{\ast}^2}{f}, \qquad \lambda_4 \equiv \left(\frac{E_{\ast}}{f}\right)^4, \qquad \Lambda_6 = \sqrt{6}\,\frac{f^3}{E_{\ast}^2}.
$$
Taking the ratio $m_{\rm false} / \Lambda_6$ yields the exact EFT validity relation:
$$
\frac{m_{\rm false}}{\Lambda_6} = \frac{\sqrt{a}\,E_{\ast}^2 / f}{\sqrt{6}\,f^3 / E_{\ast}^2} = \sqrt{\frac{a}{6}}\left(\frac{E_{\ast}}{f}\right)^4 = \sqrt{\frac{a}{6}}\,\lambda_4.
$$
Similarly, at the true vacuum $y_{\rm true}$, the curvature is $W''(y_{\rm true}) = a - 3y_{\rm true}^2 + 5y_{\rm true}^4$, giving $m_{\rm true} = \sqrt{W''(y_{\rm true})}\,E_{\ast}^2 / f$ and
$$
\frac{m_{\rm true}}{\Lambda_6} = \sqrt{\frac{W''(y_{\rm true})}{6}}\,\lambda_4.
$$
EFT control requires both perturbative quartic coupling ($\lambda_4 \lesssim 1 \ll 4\pi$) and scale separation ($m_{\rm false}, m_{\rm true} \ll \Lambda_6$).

### 1.2 Why the Historical Thin-Wall Benchmark is `EFT_BROKEN` `[AUDIT]`

In the historical thin-wall benchmark (`a = 0.180`, `f = 0.411 meV`, see [24 — Consensus Audit](24-audit-consensus-and-verification-2026-12-12.md)):
- $\lambda_4 = (E_{\ast}/f)^4 \simeq (2.2404 / 0.4108)^4 \simeq 884.4 \gg 4\pi$ (strongly non-perturbative);
- $m_{\rm false} = \sqrt{0.180}\,E_{\ast}^2/f \simeq 5.183\,\mathrm{meV}$;
- $\Lambda_6 = \sqrt{6}\,f^3/E_{\ast}^2 \simeq 0.0338\,\mathrm{meV}$.

Thus $m_{\rm false} / \Lambda_6 \simeq 153.2 \gg 1$ ($\Lambda_6 = 0.0338\,\mathrm{meV} < m_{\rm false}$). The dimension-6 operator $\varphi^6/\Lambda_6^2$ dominates at energies far below the particle mass itself, and higher-dimension operators $\varphi^{2n}/\Lambda_6^{2n-4}$ cannot be neglected. This benchmark is strictly **`EFT_BROKEN`**.

### 1.3 Thick-Wall EFT-Valid Window ($a \in [0.01, 0.08]$) `[BENCHMARK]`

The flat $O(4)$ Euclidean bounce action scales as $B(a, f) = C(a)\,(f/E_{\ast})^4$, where $C(a)$ is computed numerically by `models/vpt_bounce_scan.py`. Requiring a target nucleation rate $\varepsilon = \Gamma / H_{\infty}^4 = 10^{-3}$ with $\mathcal{A} = E_{\ast}^4$ fixes $B_{\rm target} \simeq 285.75$, which determines $f/E_{\ast} = (B_{\rm target}/C(a))^{1/4}$ and $\lambda_4 = C(a)/B_{\rm target}$.

Moving from the thin-wall limit ($a \to 3/16$) into the **thick-wall regime** $a \in [0.01, 0.08]$ reduces $C(a)$ by four orders of magnitude, raising $f > E_{\ast}$ and restoring both perturbativity and EFT scale separation:
- **Reference thick-wall benchmark ($a = 0.020$):**
  - $C = B / (f/E_{\ast})^4 = 61.3386$ (from `models/vpt_bounce_scan.py`, compared to thin-wall $B_{\rm TW}/(f/E_{\ast})^4 = 14.620$);
  - $f / E_{\ast} = (285.75 / 61.3386)^{1/4} = 1.469$ ($f \simeq 3.29\,\mathrm{meV}$);
  - $\lambda_4 = (E_{\ast}/f)^4 = 0.215 \ll 4\pi$;
  - $\Lambda_6 = 17.40\,\mathrm{meV}$, $m_{\rm false} = 0.216\,\mathrm{meV}$ ($m_{\rm false}/\Lambda_6 = 0.0124 \ll 1$), and $m_{\rm true} = 2.09\,\mathrm{meV}$, giving
    $$
    \frac{m_{\rm true}}{\Lambda_6} = 0.121 \ll 1.
    $$
This thick-wall window ($a \in [0.01, 0.08]$) is perturbative and under full EFT control (`EFT_VALID`).

### 1.4 Renormalizable Heavy-Singlet ($S$–$\varphi$) UV Completion `[DERIVATION]`

A positive sextic stabilizer $+\varphi^6/\Lambda_6^2$ together with a negative effective quartic $-\lambda_4\varphi^4/4$ arises at tree level by integrating out a heavy real singlet $S$ of mass $M_S \gg m_{\rm true}$ in the renormalizable potential:
$$
V_{\rm UV}(\varphi, S) = \frac{1}{2}m_0^2\varphi^2 + \frac{\lambda_0}{4}\varphi^4 + \frac{1}{2}M_S^2 S^2 + \mu_{S\varphi} S\varphi^2 + \frac{1}{2}\lambda_{S\varphi} S^2\varphi^2,
$$
where $\lambda_0 > 0$ and $\lambda_{S\varphi} > 0$ ensure UV stability. Solving the classical equation of motion $\partial V_{\rm UV}/\partial S = 0$ gives
$$
S(\varphi) = -\frac{\mu_{S\varphi}\varphi^2}{M_S^2 + \lambda_{S\varphi}\varphi^2}.
$$
Substituting $S(\varphi)$ back into $V_{\rm UV}$ yields the exact tree-level effective potential
$$
V_{\rm eff}(\varphi) = \frac{1}{2}m_0^2\varphi^2 + \frac{\lambda_0}{4}\varphi^4 - \frac{\mu_{S\varphi}^2\varphi^4}{2\left(M_S^2 + \lambda_{S\varphi}\varphi^2\right)}.
$$
Expanding in $\epsilon_{\rm trunc}(\varphi) \equiv \lambda_{S\varphi}\varphi^2 / M_S^2 < 1$:
$$
V_{\rm eff}(\varphi) = \frac{1}{2}m_0^2\varphi^2 + \left(\lambda_0 - \frac{2\mu_{S\varphi}^2}{M_S^2}\right)\frac{\varphi^4}{4} + \frac{\mu_{S\varphi}^2\lambda_{S\varphi}}{2M_S^4}\varphi^6 - \frac{\mu_{S\varphi}^2\lambda_{S\varphi}^2}{2M_S^6}\varphi^8 + \mathcal{O}(\varphi^{10}).
$$
Matching to the sextic VPT potential identifies:
$$
m_0^2 = m_{\rm false}^2, \qquad \frac{2\mu_{S\varphi}^2}{M_S^2} - \lambda_0 = \lambda_4, \qquad \frac{\mu_{S\varphi}^2\lambda_{S\varphi}}{2M_S^4} = \frac{1}{\Lambda_6^2}.
$$
Parameterizing the quartic cancellation ratio by $c_{\rm quart} \equiv \frac{2\mu_{S\varphi}^2}{\lambda_4 M_S^2} > 1$ (so $\lambda_0 = (c_{\rm quart} - 1)\lambda_4$), we have $\frac{\lambda_{S\varphi}}{M_S^2} = \frac{4}{c_{\rm quart}\lambda_4\Lambda_6^2}$. At the true vacuum $\varphi_{\rm true} = y_{\rm true} f$, the relative $\varphi^8$ truncation error is
$$
\epsilon_{\rm trunc} = \frac{\lambda_{S\varphi}\varphi_{\rm true}^2}{M_S^2} = \frac{2y_{\rm true}^2}{3 c_{\rm quart}}.
$$
For $a = 0.020$ ($y_{\rm true}^2 \simeq 0.9796$, $\lambda_4 = 0.215$), choosing $c_{\rm quart} \ge 14$ (e.g., $c_{\rm quart} = 15$, which keeps $\lambda_0 \simeq 3.01 < 4\pi$ perturbative) guarantees $\epsilon_{\rm trunc} < 0.05$ ($< 5\%$ truncation error) across the entire bounce trajectory $0 \le \varphi \le \varphi_{\rm true}$.

---

## 2. SM 1-Loop Coleman-Weinberg & Trace Anomaly on $A(\chi)$ `[DERIVATION]` `[AUDIT]`

### 2.1 Einstein-Frame Coleman-Weinberg Potential `[DERIVATION]`

In the Jordan frame, SM matter is minimally coupled to $\widetilde{g}_{\mu\nu} = A^2(\chi) g_{\mu\nu}$ with constant Jordan-frame masses $m_{{\rm SM},J}$. Transforming to the Einstein frame rescales all particle masses as $m_E(\chi) = A(\chi)\,m_{{\rm SM},J}$. Evaluating the 1-loop Coleman-Weinberg potential in $\overline{\mathrm{MS}}$ at a fixed Einstein-frame renormalization scale $\mu_E$:
$$
V_{\rm 1-loop}^{\rm SM}(\chi) = \frac{1}{64\pi^2}\operatorname{STr}\!\left[m_E^4(\chi)\left(\ln\frac{m_E^2(\chi)}{\mu_E^2} - c_i\right)\right],
$$
where $\operatorname{STr}(X) = \sum_i (-1)^{2s_i}(2s_i+1)n_i X_i$. Substituting $m_E(\chi) = A(\chi)\,m_{{\rm SM},J}$ and $\ln(m_E^2/\mu_E^2) = \ln(m_{{\rm SM},J}^2/\mu_E^2) + 2\ln A$ isolates the conformal-anomaly logarithm:
$$
\Delta V_{\rm 1-loop}^{\rm SM} = A^4 v_J^{\rm total} + \frac{\operatorname{STr}(m_{\rm SM}^4)}{32\pi^2}\,A^4\ln A,
$$
where $v_J^{\rm total}$ collects the $\chi$-independent Jordan-frame vacuum energy density (tree + finite 1-loop $\ln(m_{{\rm SM},J}^2/\mu_E^2) - c_i$ pieces), and the $A^4\ln A$ term encodes the SM trace anomaly.

### 2.2 Radiative Instability of the $\mathbb{Z}_2$ Symmetron (`VALID_EFT_TUNED`) `[AUDIT]`

For the $\mathbb{Z}_2$ symmetron, $A(\chi) = 1 + \frac{\chi^2}{2M^2} + \mathcal{O}(\chi^4/M^4)$, so around $\chi = 0$:
$$
A^4(\chi) = 1 + \frac{2\chi^2}{M^2} + \cdots, \qquad A^4(\chi)\ln A(\chi) = \frac{\chi^2}{2M^2} + \cdots.
$$
Even if $v_J^{\rm total}$ is sequestered or tuned to zero, the trace-anomaly term induces an irreducible radiative mass-squared shift:
$$
\delta m_{\chi,\rm anom}^2 = \frac{\operatorname{STr}(m_{\rm SM}^4)}{32\pi^2 M^2}.
$$
Using SM pole masses ($m_t \simeq 172.7\,\mathrm{GeV}$, $m_W \simeq 80.4\,\mathrm{GeV}$, $m_Z \simeq 91.2\,\mathrm{GeV}$, $m_h \simeq 125.1\,\mathrm{GeV}$), $\operatorname{STr}(m_{\rm SM}^4) \simeq -12 m_t^4 + 6 m_W^4 + 3 m_Z^4 + m_h^4 \simeq -9.97 \times 10^9\,\mathrm{GeV}^4$. At the screening scale $M = 10^{-4}M_{\rm Pl} \simeq 2.435 \times 10^{14}\,\mathrm{GeV}$:
$$
\delta m_{\chi,\rm anom} = \sqrt{\frac{|\operatorname{STr}(m_{\rm SM}^4)|}{32\pi^2 M^2}} \simeq 2.31 \times 10^{-2}\,\mathrm{eV} \sim 10^{-2}\,\mathrm{eV}.
$$
Comparing against the cosmological symmetron tachyonic mass $\mu \sim 10^{-28}\,\mathrm{eV}$ ($\mu/H_{\rm ref} = 7.78 \times 10^4$ in `models/background/symmetron_background.py`), we have $\delta m_{\chi,\rm anom} \gg \mu$, yielding a fine-tuning measure
$$
\Delta_{\rm FT} \equiv \frac{|\delta m_{\chi,\rm anom}^2|}{\mu^2} \sim 10^{52}.
$$
Because $\chi \to -\chi$ permits the $\chi^2/(2M^2)$ coupling in $A(\chi)$, the $\mathbb{Z}_2$ symmetron cannot avoid this radiative shift: its classical EFT expansion is valid ($\chi/M \ll 1$, $\Lambda_{\rm EFT} = M$), but it is severely fine-tuned (**`VALID_EFT_TUNED`**).

---

## 3. Symmetry-Protected Natural Windows (`PASS_NATURAL`) `[DERIVATION]` `[GHRT HYPOTHESIS]`

Avoiding $\Delta_{\rm FT} \sim 10^{52}$ requires a symmetry that forbids or suppresses $\chi$-dependent mass thresholds in $\Delta V_{\rm 1-loop}^{\rm SM}$. Two architectures from [23 — Comparative Tests for Candidate Unification Architectures](23-unification-architectures-comparison.md) achieve `PASS_NATURAL`.

### 3.1 Scale-Invariant Higgs–Dilaton (`docs/23` Architecture 1) `[DERIVATION]` `[GHRT HYPOTHESIS]`

Consider a classically scale-invariant Jordan-frame action with nonminimal coupling $F(\chi) = \xi\chi^2$ ($\xi > 0$) and $G_{\chi\chi} = 1$. From the Einstein-frame kinetic metric $K_{\chi\chi}^E = \frac{M_{\rm Pl}^2}{F} + \frac{3M_{\rm Pl}^2}{2F^2}(F_{,\chi})^2 = \frac{M_{\rm Pl}^2}{\xi\chi^2}(1 + 6\xi)$, the canonical Einstein-frame dilaton $\tilde{\chi}$ satisfies
$$
\frac{d\tilde{\chi}}{d\chi} = \frac{M_{\rm Pl}}{\chi}\sqrt{\frac{1+6\xi}{\xi}} \implies \chi = \chi_0 \exp\!\left(\sqrt{\frac{\xi}{1+6\xi}}\frac{\tilde{\chi}}{M_{\rm Pl}}\right).
$$
Since $A(\chi) = M_{\rm Pl}/\sqrt{F(\chi)} = M_{\rm Pl}/(\sqrt{\xi}\chi)$, the dilaton conformal coupling is constant:
$$
\beta_{\rm dil}(\xi) \equiv M_{\rm Pl}\left|\frac{d\ln A}{d\tilde{\chi}}\right| = \sqrt{\frac{\xi}{1+6\xi}}.
$$
- **Radiative protection:** In a scale-invariant renormalization prescription (where the UV subtraction scale is dynamically tied to $\chi$, $\mu_E \propto A(\tilde{\chi})$), the ratio $m_E(\tilde{\chi})/\mu_E(\tilde{\chi})$ is $\tilde{\chi}$-independent, so $\Delta V_{\rm 1-loop}^{\rm SM}$ preserves the shift symmetry $\tilde{\chi} \to \tilde{\chi} + c$ of the dilaton flat direction (`PASS_NATURAL` up to explicit scale-breaking spurions).
- **Cassini PPN window:** For a light dilaton with constant coupling $\beta_{\rm dil}(\xi)$, the solar-system PPN bound $|\gamma_{\rm PPN} - 1| = \frac{4\beta_{\rm dil}^2}{1 + 2\beta_{\rm dil}^2} \le 2.3 \times 10^{-5}$ (Cassini) requires $\beta_{\rm dil}^2 \le 5.75 \times 10^{-6}$, i.e.,
  $$
  \xi \le 5.75 \times 10^{-6}.
  $$

### 3.2 Shift-Symmetric pNGB + Pure Disformal Coupling (`docs/23` Architecture 4) `[DERIVATION]` `[GHRT HYPOTHESIS]`

Consider a pseudo-Nambu-Goldstone boson (pNGB) $\chi$ with a pure disformal matter metric ($C = 1$, $D = M_{\rm dis}^{-4}$):
$$
\widetilde{g}_{\mu\nu} = g_{\mu\nu} + \frac{1}{M_{\rm dis}^4}\partial_\mu\chi\partial_\nu\chi, \qquad U(\chi) = \Lambda_{\rm DE}^4\left[1 - \cos\!\left(\frac{\chi}{f_a}\right)\right].
$$
On a cosmological background with $X = -\frac{1}{2}g^{\mu\nu}\partial_\mu\chi\partial_\nu\chi = \frac{1}{2}\dot{\chi}^2$, Lorentzian signature and non-degeneracy of $\widetilde{g}_{\mu\nu}$ require
$$
\Delta = 1 - \frac{2DX}{C} = 1 - \frac{\dot{\chi}^2}{M_{\rm dis}^4} > 0.
$$
Because the disformal coupling depends strictly on $\partial_\mu\chi$, it preserves the continuous shift symmetry $\chi \to \chi + c$ to all loop orders. SM loops can only renormalize derivative operators ($\partial\chi$, $(\partial\chi)^4$, etc.) and cannot generate a non-derivative mass term $\delta m_\chi^2$. The tiny curvature of $U(\chi)$ ($m_\chi \sim \Lambda_{\rm DE}^2 / f_a$) is protected by the soft-breaking spurion $\Lambda_{\rm DE}^4$ itself, with radiative corrections $\delta m_\chi^2 / m_\chi^2 \sim \Lambda_{\rm DE}^4/(16\pi^2 f_a^4) \ll 1$ (`PASS_NATURAL`).

---

## 4. Clock–Switch ($\chi$–$\varphi$) Cross-Loop Bound & Frame Invariance of Cutoffs `[DERIVATION]` `[AUDIT]`

### 4.1 Clock–Switch ($\chi$–$\varphi$) Cross-Loop Bound `[DERIVATION]`

If the dark-energy clock $\chi$ triggers the VPT switch $\varphi$ at a critical value $\chi_c$ via a $\chi$-dependent quadratic coefficient $a(\chi) = a_{\rm high} - \kappa (\chi/\chi_c)^2$ in $V_{\rm PT}(\varphi,\chi)$, then the $\varphi$ mass-squared around $\chi = 0$ is
$$
m_\varphi^2(\chi) = m_\varphi^2\left(1 - \frac{\kappa}{a_{\rm high}}\frac{\chi^2}{\chi_c^2}\right), \qquad m_\varphi^2 \equiv a_{\rm high}\frac{E_{\ast}^4}{f^2}.
$$
Integrating out $\varphi$ at 1-loop generates the Coleman-Weinberg term $\Delta V_{\rm 1-loop}^{(\varphi)}(\chi) = \frac{m_\varphi^4(\chi)}{64\pi^2}\left[\ln(m_\varphi^2(\chi)/\mu^2) - \frac{3}{2}\right]$. Taking the second derivative at $\chi = 0$ gives the cross-loop radiative mass-squared shift on $\chi$:
$$
|\delta m_\chi^2|_{\varphi\text{-loop}} = \left|\frac{\partial^2 \Delta V_{\rm 1-loop}^{(\varphi)}}{\partial\chi^2}\right|_{\chi=0} \simeq \frac{\kappa}{a_{\rm high}}\frac{m_\varphi^4}{16\pi^2\chi_c^2},
$$
up to the $\mathcal{O}(1)$ logarithm $|\ln(m_\varphi^2/\mu^2) - 1|$. Thus, even in a hidden clock–switch sector decoupled from the SM, naturalness requires $\frac{\kappa}{a_{\rm high}}\frac{m_\varphi^4}{16\pi^2\chi_c^2} \lesssim m_\chi^2$, bounding the trigger scale $\chi_c$ from below for a given $m_\varphi$.

### 4.2 Frame Invariance of EFT Cutoffs `[DERIVATION]` `[AUDIT]`

Under the conformal transformation $\widetilde{g}_{\mu\nu} = A^2(\chi)\,g_{\mu\nu}$, proper lengths scale as $ds_J = A\,ds_E$, so all physical energies, masses, and momentum cutoffs transform inversely with $A(\chi)$:
$$
\Lambda_{{\rm EFT}, J} = A^{-1}(\chi)\,\Lambda_{{\rm EFT}, E}, \qquad E_J = A^{-1}(\chi)\,E_E.
$$
Consequently, every dimensionless EFT expansion ratio is **strictly frame-invariant**:
$$
\frac{E_J}{\Lambda_{{\rm EFT}, J}} = \frac{E_E}{\Lambda_{{\rm EFT}, E}}, \qquad \frac{m_J}{\Lambda_{{\rm EFT}, J}} = \frac{m_E}{\Lambda_{{\rm EFT}, E}}.
$$
A frame transformation cannot rescue an `EFT_BROKEN` benchmark or alter a radiative fine-tuning classification.

---

## 5. Reproducible Verification Commands `[BENCHMARK]`

All numerical checks, thick-wall EFT scans, heavy-singlet UV-completion residuals, SM 1-loop trace-anomaly shifts, and natural-window bounds are implemented in pure Python stdlib and can be reproduced from the repository root with:

```bash
# Sextic VPT EFT cutoff audit, thick-wall window, and heavy-singlet UV completion
python3 -B models/eft/sextic_uv_completion.py

# SM 1-loop trace anomaly, symmetron fine-tuning, natural windows, and clock-switch cross-loop
python3 -B models/eft/radiative_stability.py

# Supporting thick-wall O(4) bounce scan (a = 0.020 vs. a = 0.180)
python3 -B models/vpt_bounce_scan.py --values 0.02 0.18
```

Cross-references: [Topic 14 — Higgs portal and radiative stability of χ](topic-14-higgs-portal-radiative-stability.md), [23 — Comparative Tests for Candidate Unification Architectures](23-unification-architectures-comparison.md), and [24 — Consensus Audit, Verification Ledger & Roadmap Paths](24-audit-consensus-and-verification-2026-12-12.md).
