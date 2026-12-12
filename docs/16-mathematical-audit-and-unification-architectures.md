# 16 — Consolidated Mathematical Audit, Structural Corrections, and Unification Architectures

> This audit records earlier hypotheses and design targets. See the [current evidence by gate](31-project-review.md), including the gradient counterexample and the test of dynamical matching. The current [postulates](01-postulates.md) run from P1 through P7.

**Date:** 2026-11-21  
**Status:** `[DERIVATION]` / `[AUDIT]` / `[GHRT HYPOTHESIS]` — Consolidated technical review of the GHRT / GHRT-VPT documentation (`docs/00`–`docs/15`, `models/vpt_benchmark.py`) and candidate theoretical architectures for next-stage formulation.

---

## 1. Executive Summary of Audit Findings

1. **Algebraic, dimensional, and numerical integrity:** All equations, signs, frame transformations, and arithmetic benchmarks across `README.md`, `docs/00`–`docs/15`, and `models/vpt_benchmark.py` pass independent verification without sign errors, unit mismatches, or numerical bugs.
2. **Exact flat-space $O(4)$ bounce check:** Independent numerical shooting of the flat-space $O(4)$ bounce ODE at $a = 0.180$ yields $B_{\rm exact,\,flat} \approx 2.944 \times 10^5\,(f/E_{\ast})^4$ (satisfying 4D Derrick's theorem $S_{\rm kin}/(-2S_{\rm pot}) = 0.9992$), compared to the thin-wall degenerate approximation $B_{\rm TW} = 2.527 \times 10^5\,(f/E_{\ast})^4$ ($+16.4\%$ in $B$, shifting calibrated $f$ by $-3.7\%$, from $0.411\text{ meV}$ to $0.396\text{ meV}$).
3. **Structural corrections required at the hypothesis level:** Six conceptual conflicts in postulates `P1`–`P7` must be resolved before full numerical phenomenology: (i) conformal vs. Higgs-portal double-counting and WEP violation, (ii) sign of $\partial a/\partial\rho_{\ast}$ vs. cosmic voids, (iii) downward CDL decay (AdS crunch / cold bubble) vs. upward FGG child creation, (iv) radiation-era trace anomaly and mass-threshold kicks, (v) 4D covariance failure of spatial $G_{\rm eff}(\mathbf{k})$, and (vi) operational unification of Compton phase with $A(\chi)$.
4. **Candidate unification routes:** Four symmetry-driven coupling architectures are proposed below to resolve these conflicts cleanly and establish a falsifiable, parameter-tight research path.

---

## 2. Independent Mathematical and Numerical Verification

### 2.1 Conventions, Frame Variation, and Background Equations (`[DERIVATION]`)

- **Conventions:** Signature $(-,+,+,+)$, $c = \hbar = 1$ unless restored explicitly, reduced Planck mass $M_{\rm Pl} = (8\pi G)^{-1/2} \approx 2.435 \times 10^{27}\text{ eV}$, Einstein metric $g_{\mu\nu}$, Jordan metric $\widetilde g_{\mu\nu} = A^2(\chi)g_{\mu\nu}$, coupling $\alpha(\chi) = d\ln A/d\chi$, $\beta(\chi) = M_{\rm Pl}\alpha(\chi)$.
- **Scalar field variation:** From $T^E_{\mu\nu} = -\frac{2}{\sqrt{-g}}\frac{\delta S_m}{\delta g^{\mu\nu}}$ and $\widetilde g^{\mu\nu} = A^{-2}g^{\mu\nu}$,
  $$
  \frac{\delta S_m}{\delta\chi} = \sqrt{-g}\,\alpha(\chi)T_E \implies \Box\chi = U_{,\chi}(\chi) - \alpha(\chi)T_E.
  $$
  For a perfect fluid, $T_E = -\rho_E + 3p_E$; for nonrelativistic dust ($p_E \approx 0$), $T_E = -\rho_E$ and $\Box\chi = U_{,\chi} + \alpha\rho_E$.
- **Conserved auxiliary density:** Defining $\rho_{\ast} \equiv \rho_E/A(\chi) = A^3(\chi)\widetilde\rho$ gives $\dot\rho_{\ast} + 3H\rho_{\ast} = 0$ and $\dot\rho_E + 3H\rho_E = \alpha\dot\chi\rho_E$. The fixed-$\rho_{\ast}$ effective potential $U_{\rm eff}(\chi;\rho_{\ast}) = U(\chi) + \rho_{\ast}[A(\chi)-1]$ satisfies $\partial_\chi U_{\rm eff} = U_{,\chi} + \alpha\rho_E$. Friedmann equations use the gravitating density $\rho_E = \rho_{\ast} A(\chi)$, not $\rho_{\ast}$ alone.
- **Relativistic monoenergetic isotropic gas:** With $p = \frac{1}{3}v^2\rho$, $T = -\rho(1-v^2) = -\rho/\gamma^2 \implies |T|/\rho = \gamma^{-2}$.
- **Euclidean $O(4)$ Coleman–De Luccia system:** For $ds_E^2 = d\xi^2 + b^2(\xi)\,d\Omega_3^2$ and two canonical scalars $(\varphi,\chi)$ with $V(\varphi,\chi)$,
  $$
  \varphi'' + 3\frac{b'}{b}\varphi' = \frac{\partial V}{\partial\varphi}, \qquad \chi'' + 3\frac{b'}{b}\chi' = \frac{\partial V}{\partial\chi}, \qquad b'^2 = 1 + \frac{b^2}{3M_{\rm Pl}^2}\left[\frac{1}{2}(\varphi'^2 + \chi'^2) - V\right].
  $$
  All signs match Lorentzian-to-Euclidean continuation (recovering $b(\xi) = H^{-1}\sin(H\xi)$ for pure de Sitter).

### 2.2 Sixth-Order Potential and Thin-Wall vs. Exact $O(4)$ Bounce (`[DERIVATION]` / `[BENCHMARK]`)

For $U_{\rm eff}(y;\rho_{\ast}) = U_0 + E_{\ast}^4 W(y)$ with $y = \chi/f$ and $W(y) = \frac{a}{2}y^2 - \frac{1}{4}y^4 + \frac{1}{6}y^6$:

- **Extrema:** $W'(y) = y(a - y^2 + y^4) = 0 \implies y_\pm^2 = [1 \pm \sqrt{1-4a}]/2$ for $0 \le a \le 1/4$, with $W''(y_\pm) = \pm 2y_\pm^2\sqrt{1-4a}$ (confirming $y_-$ is the barrier maximum and $y_+$ the local minimum).
- **Exact degeneracy at $a = 3/16$:**
  $$
  W(y)\Big|_{a=3/16} = \frac{1}{6}y^2\left(y^2 - \frac{3}{4}\right)^2, \qquad \sigma_{\rm deg} = f E_{\ast}^2\int_0^{\sqrt{3}/2}\sqrt{2W(y)}\,dy = \frac{9}{64\sqrt{3}}\,f E_{\ast}^2 \approx 0.0811898816\,f E_{\ast}^2.
  $$
- **Thin-wall vs. exact numerical $O(4)$ shooting at $a = 0.180$:**
  - Asymmetry-to-barrier ratio: $\Delta W / W(y_-) = 0.2987$.
  - Thin-wall formula using $\sigma_{\rm deg}$: $B_{\rm TW} = 252724.00372\,(f/E_{\ast})^4$, dimensionless wall radius $r_{\rm TW} = 85.76$.
  - Exact flat-space $O(4)$ ODE solution ($y'' + \frac{3}{r}y' = W'(y)$, Derrick check $S_{\rm kin}/(-2S_{\rm pot}) = 0.9992$):
    $$
    B_{\rm exact,\,flat} \approx 2.944 \times 10^5\left(\frac{f}{E_{\ast}}\right)^4 \qquad \left(\frac{B_{\rm exact,\,flat}}{B_{\rm TW}} \approx 1.164\right).
    $$
    Calibrating to $B_{\rm obj}=285.75$ shifts $f$ by $-3.72\%$, from $0.410822$ to $0.395531\,\mathrm{meV}$. Holding the original $f$ and prefactor fixed instead changes the rate by a factor $4.65747\times10^{-21}$. The [updated numerical comparison](topic9-flat-o4-bounce-scan.md#zero-density-recalibration) gives a coefficient of $294129.160$ and retains the gravitational CDL calculation as an open step.

### 2.3 Consolidated Numerical Verification Table (`models/vpt_benchmark.py`)

| Quantity | Analytical Expression | Repo Value | Independent Check | Status |
| :--- | :--- | :--- | :--- | :--- |
| Barrier & true min ($a=0.180$) | $y_\pm = \sqrt{(1 \pm \sqrt{1-4a})/2}$ | $0.48520601$, $0.87439987$ | $0.48520600665$, $0.87439986911$ | Verified |
| Potential drop $\Delta W$ | $-W(y_+)$ | $0.002840086392$ | $0.0028400863927$ | Verified |
| Degenerate tension coeff. | $9 / (64\sqrt{3})$ | $0.0811898816$ | $0.081189881605$ | Verified |
| Thin-wall action coeff. $B_{\rm TW}$ | $27\pi^2\sigma_{\rm deg}^4 / (2\Delta W^3)$ | $252724.00372$ | $252724.003715$ ($O(4)$ exact: $2.944\times 10^5$) | Verified |
| Reference $H_0$, $H_\infty$ | $67.4\text{ km/s/Mpc}$, $H_0\sqrt{\Omega_\Lambda}$ | $2.1843$, $1.8078 \times 10^{-18}\text{ s}^{-1}$ | $2.184285$, $1.807818 \times 10^{-18}\text{ s}^{-1}$ | Verified |
| Dark-energy scale $E_{\ast}$ | $(u_\Lambda\hbar^3 c^3)^{1/4}$ | $2.240365\text{ meV}$ | $2.240365323\text{ meV}$ | Verified |
| Target bounce action $B_{\rm obj}$ | $4\ln(E_{\ast}/(\hbar H_\infty)) - \ln(10^{-3})$ | $285.749$ | $285.74895$ | Verified |
| Calibrated $f$, $R_{\rm flat}$ | $E_{\ast}(B_{\rm obj}/B_{\rm TW})^{1/4}$, $3\sigma/\Delta U$ | $0.410822\text{ meV}$, $1.385\text{ mm}$ | $0.4108217\text{ meV}$, $1.38514\text{ mm}$ | Verified |
| Local false-vacuum mass $m_\chi$ | $\sqrt{a}\,E_{\ast}^2/f$ | $5.183\text{ meV}$ | $5.183470\text{ meV}$ | Verified |
| Mass hierarchy $m_\chi/(\hbar H_\infty)$ | $m_\chi / (\hbar H_0\sqrt{\Omega_\Lambda})$ | $4.36 \times 10^{30}$ | $4.356123 \times 10^{30}$ | Verified |
| Fifth-force coupling $\beta$ ($\Delta a=0.01$) | $M_{\rm Pl} f y_+ / M^2$ ($M=2.79\text{ meV}$) | $1.13 \times 10^{29}$ | $1.127031 \times 10^{29}$ | Verified |
| Planck-scale shift $\Delta a(M_{\rm Pl})$ | $(\Omega_m/\Omega_\Lambda)(f/M_{\rm Pl})^2$ | $1.31 \times 10^{-62}$ | $1.308967 \times 10^{-62}$ | Verified |
| Max photon temp ($u_\Lambda$, $\Delta U$) | $[30\Delta U/(\pi^2 g_{\ast})]^{1/4}/k_B$ ($g_{\ast}=2$) | $28.866\text{ K}$, $6.664\text{ K}$ | $28.86648\text{ K}$, $6.66387\text{ K}$ | Verified |
| BBN energy deficit $u_{\rm rad}/u_\Lambda$ | $\frac{\pi^2}{30}(10.75)(5.96\text{ MeV}/E_{\ast})^4$ | $1.771 \times 10^{38}$ | $1.771318 \times 10^{38}$ | Verified |
| Worldline $\tau$, $P(10^{14}\text{ yr})$ | $3/(4\pi\varepsilon H_\infty)$, $e^{-10^{14}/\tau}$ | $4.18\times 10^{12}\text{ yr}$, $4.18\times 10^{-11}$ | $4.18459\times 10^{12}\text{ yr}$, $4.18382\times 10^{-11}$ | Verified |
| $T_{\rm GH}$, $E_{\rm Landauer}$ | $\hbar H_\infty/(2\pi k_B)$, $k_B T_{\rm GH}\ln 2$ | $2.20\times 10^{-30}\text{ K}$, $2.10\times 10^{-53}\text{ J}$ | $2.19770\times 10^{-30}\text{ K}$, $2.10318\times 10^{-53}\text{ J}$ | Verified |
| $1\text{ g}$ at $0.1c$ kinetic energy | $(\gamma - 1)mc^2$ | $4.53\times 10^{11}\text{ J}$ ($108.2\text{ t TNT}$) | $4.52776\times 10^{11}\text{ J}$ ($108.216\text{ t TNT}$) | Verified |

---

## 3. Six Structural Corrections to the Set of Hypotheses (`P1`–`P7`)

Beyond arithmetic checks, the current postulate architecture requires six structural corrections:

### S1. Conformal Coupling (`P2`) vs. Explicit Higgs Portal (`P3`): Double-Counting and WEP Violation
- **Issue:** At tree level in the Standard Model, all kinetic, gauge, Yukawa, and quartic Higgs terms are conformally invariant in $d=4$. Under $\widetilde g_{\mu\nu} = A^2(\chi)g_{\mu\nu}$, the classical trace coupling in the Einstein frame comes *entirely* from the rescaled Higgs mass term $-\mu_H^2 A^2(\chi)H_E^\dagger H_E$ (plus the QCD trace anomaly giving $\Lambda_{\rm QCD}(\chi) \propto A(\chi)$).
- **Consequence:** Adding a separate Einstein-frame portal $\mathcal{L}_{\rm portal}(H_E,\chi)$ on top of universal conformal coupling breaks universality: $v(\chi)/\Lambda_{\rm QCD}(\chi)$ becomes $\chi$-dependent, inducing tree-level Weak Equivalence Principle (WEP) violations in $m_e/m_p$ constrained by MICROSCOPE and atomic clocks.
- **Correction:** Either (a) derive $A(\chi)$ emergently from scale-invariant Higgs–scalar mixing (see Architecture 1), or (b) explicitly track and bound the resulting non-universal $\delta(m_e/m_p)$ shift.

### S2. Sign of $\partial a/\partial\rho_{\ast} > 0$ (`P2` + `P5`) Invalidates "Vacuum-Cavity Triggering"
- **Issue:** In $a(\rho_{\ast}) = a_0 + \rho_{\ast} f^2/(M^2 E_{\ast}^4)$ ($M^2 > 0$), dense matter stabilizes $y=0$ (screened phase) while low density drives $a \to a_0$ (metastable false vacuum).
- **Consequence:** Emptying a laboratory cavity with ordinary matter ($\rho_{\ast} \ge 0$) can at best reach $a \to a_0$, which is already realized across tens of Mpc in intergalactic voids for billions of years. If $a_0$ were supercritical, voids would have decayed spontaneously long ago; if subcritical, emptying a cavity cannot cross the threshold.
- **Correction:** Local triggering requires an active control source of opposite sign (e.g., an excited secondary field or resonant phase pump), not mere evacuation of dust density $\rho_{\ast}$.

### S3. Downward CDL Decay vs. Upward FGG Child Creation (`P5`–`P6`)
- **Issue:** The current sixth-order potential models downward decay from our present vacuum ($u_\Lambda \approx (2.24\text{ meV})^4$) to $U_{\rm true} = U_0 - \Delta U$.
- **Consequence:** Downward decay from today's vacuum produces either an AdS Big Crunch (if $U_{\rm true} < 0$, Coleman–De Luccia 1980) or a cold bubble ($T \lesssim 29\text{ K}$, $10^{38}$ below BBN).
- **Correction:** Formally split GHRT-VPT into two distinct branches:
  - **Branch A (Cosmological Origin):** High-energy parent de Sitter space ($V_{\rm parent} \gg (\text{GeV})^4$) decays *downward* via CDL into our bubble, inflating along an interior plateau and reheating to $T_{\rm RH} \gg 6\text{ MeV}$ before settling at $u_\Lambda$.
  - **Branch B (Late-Time Child Creation):** Starting from our low-energy vacuum $u_\Lambda$, forming a hot child universe requires an *upward* excitation into a localized high-energy false-vacuum pocket ($V_{\rm high} \gg (\text{GeV})^4$) above the Farhi–Guth–Guven (1990) gravitational tunneling threshold.

### S4. Radiation-Era Quantum Trace Anomaly and Mass-Threshold Kicks (`docs/04`)
- **Issue:** Treating radiation as strictly traceless ($T = -\rho + 3p = 0$) neglects quantum and thermal SM effects.
- **Correction:** Include the conformal anomaly $\langle T^\mu{}_\mu\rangle = \sum_i \frac{\beta(g_i)}{2g_i}\langle F^{(i)}_{\mu\nu}F^{(i)\mu\nu}\rangle \neq 0$ and the Standard Model mass-threshold function $\Sigma(T) = (\rho - 3p)/\rho_{\rm rad}$, which delivers $\mathcal{O}(10^{-2}\text{–}10^{-1})\,\rho_{\rm rad}$ kicks to $\chi$ as $T$ crosses $m_t, m_H, m_{W,Z}, m_b, m_c, m_\tau, T_{\rm QCD}, m_\mu, m_e$.

### S5. 4D Covariance Failure of the Spatial Filter $G_{\rm eff}(\mathbf{k})$ (`P4`, `docs/06`)
- **Issue:** A spatial-Fourier degravitation ansatz $G_{\rm eff}(\mathbf{k}\to 0) \to 0$ breaks 4D diffeomorphism invariance and annihilates homogeneous FLRW cosmology ($\mathbf{k} = \mathbf{0}$ identically for matter and radiation as well as $\Lambda$).
- **Candidate routes:** Derive covariant equations with a conserved effective source. A direct d'Alembertian filter has a [conservation obstruction on a dust background](06-vacuum-degravitation.md#conservation-check-for-a-covariant-filter). A covariant 4-form is another candidate (Architecture 3).

### S6. Exact Operational Bridge Between Compton Phase (`docs/08`) and $A(\chi)$
- **Issue:** Proper-time Compton phase $d\phi = -(mc^2/\hbar)\,d\tau$ was previously disconnected from the scalar-tensor action.
- **Correction:** Under $\widetilde g_{\mu\nu} = A^2(\chi)g_{\mu\nu}$, Jordan proper time obeys $d\widetilde\tau = A(\chi)\,d\tau_E$, so in the Einstein frame:
  $$
  d\phi = -\frac{m_0 c^2}{\hbar}\,d\widetilde\tau = -\frac{m_0 A(\chi(x))\,c^2}{\hbar}\,d\tau_E = -\omega_C^{\rm eff}(\chi(x))\,d\tau_E.
  $$
  The conformal factor contributes to the gravitational redshift through the Jordan lapse. The full signal also depends on the Einstein metric, and the universal factor cancels from co-located clock ratios. See the [clock comparison derivation](08-time-compton-phase.md#clock-comparisons-with-a-universal-conformal-coupling).

---

## 4. Four Candidate Unification Architectures (`[GHRT HYPOTHESIS]` / `[LITERATURE]`)

To move toward a symmetry-protected, internally consistent, and falsifiable framework, four concrete coupling architectures are proposed:

### Architecture 1 — Scale-Invariant Higgs–Dilaton Unification
Forbids explicit mass scales in the classical Jordan-frame action so both $M_{\rm Pl}$ and the electroweak VEV $v$ emerge from spontaneous breaking of scale invariance:
$$
S = \int d^4x\,\sqrt{-\widetilde g}\left[\frac{\xi}{2}\chi^2\widetilde R - \frac{1}{2}(\widetilde\partial\chi)^2 - \widetilde D_\mu H^\dagger \widetilde D^\mu H - \lambda_H\left(H^\dagger H - \frac{\alpha}{2}\chi^2\right)^2 - \frac{\lambda_\chi}{4}\chi^4\right].
$$
- **Resolves:** S1 (no Higgs/conformal double-counting), S6 (exact Compton frequency scaling), and radiative stability (scale invariance becomes shift symmetry $\sigma \to \sigma + c$ in the Einstein frame, with $A(\sigma) = e^{\sigma/M_{\ast}}$ and $M_{\ast} = M_{\rm Pl}\sqrt{6 + 1/\xi}$).

### Architecture 2 — Two-Scalar "Clock & Switch" Hybrid Mechanism ($\chi$–$\varphi$)
Decouples the ultralight environmental sensor $\chi$ from the high-energy transition field $\varphi$:
$$
V(\chi,\varphi;\rho_{\ast}) = U_{\rm DE}(\chi) + \rho_{\ast}[A(\chi)-1] + V_0\left[a_{\rm eff}(\chi)\frac{\varphi^2}{2F^2} - \frac{\varphi^4}{4F^4} + \frac{\varphi^6}{6F^6}\right], \qquad a_{\rm eff}(\chi) = a_{\rm high} - \kappa\frac{\chi^2}{\chi_c^2}.
$$

#### Thresholds at fixed $\chi$ (`[DERIVATION]`)

Take $V_0>0$, $F>0$, $\chi_c>0$, and $\kappa>0$. Write $x=\varphi/F$, $a=a_{\rm eff}(\chi)$, and $W(x)=a x^2/2-x^4/4+x^6/6$. At a nonzero stationary point, $z=x^2>0$ obeys $a=z-z^2$. Substituting this into the potential and its curvature gives

$$
W(x)-W(0)=\frac{z^2(3-4z)}{12},\qquad W''(x)=2z(2z-1),\qquad W''(0)=a.
$$

As $|\chi|$ increases and $a$ decreases, the potential passes through three distinct thresholds when $a_{\rm high}>1/4$.

| $a$ | Value of $\lvert\chi\rvert$ | What happens at fixed $\chi$ |
| --- | --- | --- |
| $1/4$ | $\chi_c\sqrt{(a_{\rm high}-1/4)/\kappa}$ | The barrier and outer minimum meet at $z=1/2$. They are distinct just below this value of $a$. |
| $3/16$ | $\chi_c\sqrt{(a_{\rm high}-3/16)/\kappa}$ | The outer minima at $z=3/4$ have the same energy as the origin. For $0<a<3/16$, the origin is metastable. |
| $0$ | $\chi_c\sqrt{a_{\rm high}/\kappa}$ | The barrier nearest the origin disappears. The quadratic term vanishes and the negative quartic makes the origin unstable. |

Here $\chi_c$ sets the scale of the coupling. At $|\chi|=\chi_c$ the coefficient is $a_{\rm high}-\kappa$. This coincides with loss of local stability only if $\kappa=a_{\rm high}$. The condition for positive curvature in the $\varphi$ direction in a void is $a_{\rm eff}(\chi_{\rm void})>0$. A metastable minimum can still decay by [quantum tunneling](https://doi.org/10.1103/PhysRevD.15.2929), so assessing void survival requires the decay rate.

For the full potential at fixed $\rho_{\ast}$, define $Q(\chi)=U_{\rm DE}(\chi)+\rho_{\ast}[A(\chi)-1]$. On the $\varphi=0$ branch, a stationary point requires $Q'(\chi)=0$. With canonical kinetic terms the Hessian there is diagonal, with entries $Q''(\chi)$ and $V_0a_{\rm eff}(\chi)/F^2$. Both must be positive for a minimum with positive curvature in both field directions. Along the outer branch, $\chi$ can relax, so equality of energies at fixed $\chi$ alone leaves the degeneracy and decay rate of the full system undetermined.

This architecture assigns independent scales to the cosmological and transition sectors. Its viability requires a background solution for $\chi$, the two-field decay dynamics, and an explicit reheating channel.

### Architecture 3 — Covariant 4-Form Gauge Field & Quantized Vacuum Cascade
Uses a covariant 4-form $F_{\mu\nu\rho\sigma} = 4\partial_{[\mu}A_{\nu\rho\sigma]}$ coupled to $\chi$. The 4-form has no local propagating degrees of freedom in four dimensions. The Einstein-frame action, including the bare vacuum energy density, is
$$
S = \int d^4x\,\sqrt{-g}\left[\frac{M_{\rm Pl}^2}{2}R - \frac{1}{2}(\partial\chi)^2 - U(\chi) - \Lambda_{\rm bare} - \frac{Z(\chi)}{2\cdot 4!}F_{\mu\nu\rho\sigma}F^{\mu\nu\rho\sigma}\right] + S_{\rm mem} + S_{\partial},
$$
where $S_{\partial}$ supplies the 4-form boundary term for fixed flux. A charged membrane can connect distinct flux branches, as in the [Brown–Teitelboim mechanism](https://doi.org/10.1016/0550-3213(88)90559-7). Within a fixed branch the stationary vacuum energy shifts by the full amount of any constant term added to the potential. A separate condition would be required to cancel that shift. See the [fixed-flux derivation](06-vacuum-degravitation.md#vacuum-energy-from-a-four-form-at-fixed-flux).

### Architecture 4 — Derivative / Axial CP and Disformal Metric Couplings
Combines derivative and axial CP couplings with a metric that depends on the scalar gradient.

1. **Spontaneous bubble-wall baryogenesis (Cohen–Kaplan / axial CP):**
   $$
   \mathcal{L}_{\rm CP} = \frac{\partial_\mu\varphi}{\Lambda_{\rm CP}}\,J^\mu_{B-L} + \frac{\varphi}{f_\varphi}\frac{g^2}{32\pi^2}W^a_{\mu\nu}\widetilde W^{a\,\mu\nu}.
   $$
   Produces an effective chemical potential $\mu_{\rm eff} = \dot\varphi/\Lambda_{\rm CP}$ inside moving bubble walls while vanishing today ($\dot\varphi = 0$).
2. **Disformal metric coupling (Bekenstein):**
   $$
   \widetilde g_{\mu\nu} = A^2(\chi)g_{\mu\nu} + \frac{1}{M_{\rm dis}^4}\partial_\mu\chi\,\partial_\nu\chi.
   $$
   The derivative term vanishes for constant $\chi$. A nonconstant $A(\chi)$ can still give a conformal response.

#### Lorentzian domain and matter null cone

Write $C=A^2>0$, $D=M_{\rm dis}^{-4}>0$, $v_\mu=\partial_\mu\chi$, and $X=-g^{\mu\nu}v_\mu v_\nu/2$. The determinant lemma and rank-one inverse give

$$
\Delta=1-\frac{2DX}{C},\qquad
\det\widetilde g=C^4\Delta\det g,\qquad
\widetilde g^{\mu\nu}=\frac{1}{C}\left(g^{\mu\nu}-\frac{D}{C\Delta}v^\mu v^\nu\right).
$$

At $\Delta=0$ the metric is degenerate. For $\Delta>0$, the signature stays $(-,+,+,+)$ along the continuous interpolation from $Cg$ to $\widetilde g$ because the determinant never vanishes. With $D>0$, $\Delta<0$ requires a timelike scalar gradient. In a local orthonormal frame aligned with that gradient, the rank-one term then flips the sole negative eigenvalue and the metric is positive definite. The Lorentzian matter metric therefore requires $\Delta>0$. [Bekenstein (1993)](https://arxiv.org/abs/gr-qc/9211017) · [Zumalacárregui and García-Bellido (2014)](https://doi.org/10.1103/PhysRevD.89.064046)

For flat FLRW, $ds^2=-dt^2+a(t)^2d\mathbf{x}^2$ and $\chi=\chi(t)$, the matter metric is $d\widetilde s^2=-C\Delta\,dt^2+Ca^2d\mathbf{x}^2$. Thus $|\dot\chi|<A M_{\rm dis}^2$ and a ray null in $\widetilde g$ has speed

$$
a\left|\frac{d\mathbf{x}}{dt}\right|=\sqrt{\Delta}
=\sqrt{1-\frac{\dot\chi^2}{A^2M_{\rm dis}^4}}.
$$

This speed compares the matter null cone with the $g$ null cone using local $g$ rods and time. Matter measures unit null speed in its own metric. The result constrains the allowed background for the metric ansatz. Determining the kinetic stability and signal speeds of the full coupled system requires its perturbation equations.

---

## 5. Four-Stage Path Toward Theoretical Irrefutability

1. **Stage I — Symmetry-Locked Action:** Select one minimal combination (e.g., Architecture 1 + 2 + derivative CP from Architecture 4) so every operator follows from declared symmetries with no ad-hoc functions.
2. **Stage II — Mathematical Consistency Proofs:** Prove positive-definite kinetic matrix (no ghosts), $0 < c_s^2 \le 1$, exact tensor speed $c_T = c$ (GW170817 compliance), 1-loop radiative stability, and numerical $O(4)$ Coleman–De Luccia bounces with gravity.
3. **Stage III — Parameter-Free Cross-Scale Predictions ("Golden Relation"):** Eliminate free couplings to link distinct observables—for example, tying anomalous orbital atomic-clock redshifts $(\Delta\omega/\omega)_{\rm clock}$ directly to cosmic structure growth $\Delta(f\sigma_8)(z)$ and stochastic gravitational-wave spectra $\Omega_{\rm GW}(f)$ from vacuum transitions.
4. **Stage IV — Two-Track Publication Discipline:**
   - **Track 1 (Core Fundamental Physics):** Scale symmetry, trace/disformal coupling, two-field CDL bounces, baryogenesis, and precision constraints (atomic clocks, MICROSCOPE, LHC, CMB/BAO/GWs).
   - **Track 2 (Cosmological Thermodynamics & Information Horizons):** Formal GR and quantum-information analysis of causal structure and correlation transfer across CDL or FGG geometries, strictly grounded in the verified solutions of Track 1.
