# Topic 14 — Higgs portal and radiative stability of χ

**Status:** Conditional benchmarks. GHRT has not selected a portal action, and these calculations do not solve the naturalness problem.

## Assumptions and conventions

Use $c=\hbar=1$, $H^0=(v+h)/\sqrt2$, $v=246\,\mathrm{GeV}$, and the GHRT metric signature. The illustrative target $m_\chi=10^{-33}\,\mathrm{eV}=10^{-42}\,\mathrm{GeV}$ shows the hierarchy; it is not a prediction. The placement of the Higgs in the conformal matter action and any additional portal must be specified in a chosen frame without double counting.

## 1. Renormalizable even portal

Choose the benchmark potential
$$
V=-\mu_H^2H^\dagger H+\lambda_H(H^\dagger H)^2+U(\chi)+\frac{\lambda_{H\chi}}2(H^\dagger H)\chi^2,
$$
where $\lambda_{H\chi}$ is dimensionless. Along the radial direction $H^\dagger H=r^2/2$, the portal is $\lambda_{H\chi}r^2\chi^2/4$. At the centered stationary point $(r,\chi)=(v,0)$, assuming $U'(0)=0$,
$$
m_{\chi,\mathrm{tree}}^2=U''(0)+\frac{\lambda_{H\chi}v^2}{2},\qquad M_{h\chi}^2=0.
$$
**Derivation:** put $r=v+h$. The portal contains $\lambda_{H\chi}(v+h)^2\chi^2/4$. At $h=0$ its coefficient of $\chi^2$ is $\lambda_{H\chi}v^2/4$; comparing with $m^2\chi^2/2$ gives $\delta m_\chi^2=\lambda_{H\chi}v^2/2$. There is no $h\chi$ term at $\chi=0$. For a displaced vacuum $\chi=w+\delta\chi$, the cross term is $\lambda_{H\chi}vw\,h\delta\chi$.

At a stationary point with $v\ne0$, the radial mass matrix is
$$
\mathcal M^2=\begin{pmatrix}2\lambda_Hv^2&\lambda_{H\chi}vw\\\lambda_{H\chi}vw&U''(w)+\lambda_{H\chi}v^2/2\end{pmatrix}.
$$
For small mixing, $|\theta|\simeq|\lambda_{H\chi}vw|/|m_h^2-m_\chi^2|$. Local stability requires positive eigenvalues; phenomenological bounds depend on the vacuum and spectrum.

Without a cancellation against $U''(0)$, requiring $|\delta m_\chi^2|\le m_\chi^2$ gives
$$
|\lambda_{H\chi}|\le\frac{2m_\chi^2}{v^2}.
$$
**Numerical check:** $m_\chi^2=10^{-84}\,\mathrm{GeV}^2$ and $v^2=6.0516\times10^4\,\mathrm{GeV}^2$, hence $2m_\chi^2/v^2=3.30\times10^{-89}$. The hierarchy is $m_h/m_\chi\simeq1.25\times10^{44}$ for $m_h=125\,\mathrm{GeV}$. This is a no-cancellation condition, not an experimental limit.

**One-loop threshold estimate:** the portal permits a correction of order $|\delta m_\chi^2|\sim|\lambda_{H\chi}|m_h^2/(16\pi^2)$, with an order-one factor depending on multiplicities and conventions. Requiring it below $10^{-84}\,\mathrm{GeV}^2$ gives
$$
|\lambda_{H\chi}|\lesssim16\pi^2\frac{10^{-84}}{125^2}=1.01\times10^{-86}.
$$
This is not a complete quantum effective-potential calculation. Physical matching requires the Lagrangian, regularization, renormalization conditions and thresholds. A cutoff term $\propto \lambda_{H\chi}\Lambda^2$ indicates Wilsonian sensitivity to thresholds, not a scheme-independent observable by itself.

The symmetry $\chi\mapsto-\chi$ forbids odd operators but permits both $m_\chi^2\chi^2$ and the even portal; it does not protect an ultralight mass. The singlet example is an operator benchmark rather than proof of GHRT viability ([Karahan and Korutlu, 2014](https://arxiv.org/abs/1404.0175)).

## 2. Periodic portal

Consider separately
$$
V_{H\chi}=\varepsilon_H(H^\dagger H)[1-\cos(\chi/f)],
$$
with $[\varepsilon_H]=\mathrm{mass}^2$ and $[f]=\mathrm{mass}$. For $|\chi/f|\ll1$, using $1-\cos x=x^2/2+O(x^4)$ and $H^\dagger H=v^2/2$ gives
$$
V_{H\chi}\simeq \varepsilon_H\frac{v^2}{2}\frac{\chi^2}{2f^2}=\frac{\varepsilon_Hv^2}{4f^2}\chi^2,
\qquad \delta m_\chi^2=\frac{\varepsilon_Hv^2}{2f^2}.
$$
The mass dimension is two. Without cancellation, $|\varepsilon_H|/f^2\lesssim3.30\times10^{-89}$; the sign also matters for stability. Discrete periodicity does not itself enforce the continuous shift $\chi\to\chi+c$. An axion-like proposal must specify all breaking spurions, anomalies, gravitational assumptions and the effective potential; that matching is outstanding.

## 3. Shift-symmetric derivative portal

An alternative dimension-six EFT operator is
$$
\mathcal L_{\rm der}=\frac{c_H}{\Lambda^2}(H^\dagger H)\partial_\mu\chi\partial^\mu\chi.
$$
It respects $\chi\to\chi+c$ and generates no tree-level mass. With signature $(-,+,+,+)$ and canonical term $-\frac12(\partial \chi)^2$, the Higgs vacuum gives $-\frac12 Z_\chi(\partial \chi)^2$, where $Z_\chi=1-c_Hv^2/\Lambda^2$. Require $Z_\chi>0$ and EFT validity. If the shift symmetry is exact throughout the quantum theory, diagrams respecting it cannot generate a potential. With soft breaking, the spurions and their corrections must be specified. See Bauer, Rostagni and Spinner, [The Axion-Higgs Portal](https://arxiv.org/abs/2207.05762), [Phys. Rev. D](https://doi.org/10.1103/PhysRevD.107.015007). This does not establish a GHRT portal or protect the mass after including $U_{\rm DE}$, $A(\chi)$, gravity or other breaking terms.

## 4. Candidate protections and limitations

| Candidate | Possible protection | Outstanding check |
|---|---|---|
| $Z_2:\chi\to-\chi$ | Forbids odd terms. | Allows the mass and $H^\dagger H\chi^2$ portal. |
| Approximate continuous shift | Forbids a potential in the exact limit and permits derivatives. | Identify breaking by $U_{\rm DE}$, matter, portal, transition and gravity; calculate thresholds. |
| Pseudo-Nambu–Goldstone field / axion | Small, identified breaking can produce a technically natural small mass. | Periodicity alone fixes neither the total amplitude nor contributions from other sectors. |
| Classical scale symmetry / Higgs–dilaton | May give a classical flat direction and relate scales. | Trace anomalies and quantum scale generation can lift it; protection is not automatic. |

Technical naturalness asks whether a symmetry is restored when a small parameter vanishes (['t Hooft](https://doi.org/10.1007/978-1-4684-7571-5_9)); it does not establish protection in a complete GHRT model. For the quantitative 1-loop SM trace-anomaly audit of $A(\chi)$, the $\Delta_{\rm FT} \sim 10^{52}$ symmetron fine-tuning diagnosis (`VALID_EFT_TUNED`), and the two `PASS_NATURAL` windows (scale-invariant Higgs–dilaton with $\xi \le 5.75\times 10^{-6}$ and shift-symmetric pNGB with pure disformal coupling), see [25 — EFT Cutoff & Radiative Stability Resolution](25-eft-cutoff-and-radiative-stability-resolution.md).

## 5. Verification path

1. Fix the Einstein or Jordan frame, assign SM fields to an action, and state symmetries, dimensions and EFT domain; check Higgs contributions for double counting.
2. Expand around the vacuum, derive stationarity and the full Higgs–$\chi$–$\varphi$ mass matrix, then check eigenvalues and mixing.
3. Specify regularization, renormalization conditions and thresholds. Calculate matching and running of masses, mixing and potential operators, distinguishing finite terms from cutoff sensitivity.
4. Identify every symmetry-breaking spurion and inspect all coupled sectors, anomalies and gravitational assumptions.
5. With a fixed vacuum and parameters, compare mixing and couplings with collider, fifth-force and equivalence-principle constraints, then use the same parameters in cosmology and the thermal history.

These are benchmark derivations. No complete quantum potential, allowed parameter region or selected GHRT architecture has been established. Reproducible numerical checks of the SM 1-loop trace-anomaly shift, natural windows, and clock–switch ($\chi$–$\varphi$) cross-loop bound are provided in `models/eft/radiative_stability.py` and documented in [25 — EFT Cutoff & Radiative Stability Resolution](25-eft-cutoff-and-radiative-stability-resolution.md).
