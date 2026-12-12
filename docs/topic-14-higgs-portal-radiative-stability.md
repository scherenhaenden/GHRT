# Topic 14 — Higgs portal and radiative stability of χ

**Status:** Conditional benchmarks. GHRT has not selected a portal action, and these calculations do not solve the naturalness problem.

## Assumptions and conventions

Use $c=\hbar=1$, $H^0=(v+h)/\sqrt2$, $v=246\,\mathrm{GeV}$, and the GHRT metric signature. The illustrative target $m_χ=10^{-33}\,\mathrm{eV}=10^{-42}\,\mathrm{GeV}$ shows the hierarchy; it is not a prediction. The placement of the Higgs in the conformal matter action and any additional portal must be specified in a chosen frame without double counting.

## 1. Renormalizable even portal

Choose the benchmark potential
$$
V=-μ_H^2H^\dagger H+λ_H(H^\dagger H)^2+U(χ)+\frac{λ_{Hχ}}2(H^\dagger H)χ^2,
$$
where $λ_{Hχ}$ is dimensionless. Along the radial direction $H^\dagger H=r^2/2$, the portal is $λ_{Hχ}r^2χ^2/4$. At the centered stationary point $(r,χ)=(v,0)$, assuming $U'(0)=0$,
$$
m_{χ,\mathrm{tree}}^2=U''(0)+\frac{λ_{Hχ}v^2}{2},\qquad M_{hχ}^2=0.
$$
**Derivation:** put $r=v+h$. The portal contains $λ_{Hχ}(v+h)^2χ^2/4$. At $h=0$ its coefficient of $χ^2$ is $λ_{Hχ}v^2/4$; comparing with $m^2χ^2/2$ gives $δm_χ^2=λ_{Hχ}v^2/2$. There is no $hχ$ term at $χ=0$. For a displaced vacuum $χ=w+δχ$, the cross term is $λ_{Hχ}vw\,hδχ$.

At a stationary point with $v\ne0$, the radial mass matrix is
$$
\mathcal M^2=\begin{pmatrix}2λ_Hv^2&λ_{Hχ}vw\\λ_{Hχ}vw&U''(w)+λ_{Hχ}v^2/2\end{pmatrix}.
$$
For small mixing, $|θ|\simeq|λ_{Hχ}vw|/|m_h^2-m_χ^2|$. Local stability requires positive eigenvalues; phenomenological bounds depend on the vacuum and spectrum.

Without a cancellation against $U''(0)$, requiring $|δm_χ^2|\le m_χ^2$ gives
$$
|λ_{Hχ}|\le\frac{2m_χ^2}{v^2}.
$$
**Numerical check:** $m_χ^2=10^{-84}\,\mathrm{GeV}^2$ and $v^2=6.0516\times10^4\,\mathrm{GeV}^2$, hence $2m_χ^2/v^2=3.30\times10^{-89}$. The hierarchy is $m_h/m_χ\simeq1.25\times10^{44}$ for $m_h=125\,\mathrm{GeV}$. This is a no-cancellation condition, not an experimental limit.

**One-loop threshold estimate:** the portal permits a correction of order $|δm_χ^2|\sim|λ_{Hχ}|m_h^2/(16π^2)$, with an order-one factor depending on multiplicities and conventions. Requiring it below $10^{-84}\,\mathrm{GeV}^2$ gives
$$
|λ_{Hχ}|\lesssim16π^2\frac{10^{-84}}{125^2}=1.01\times10^{-86}.
$$
This is not a complete quantum effective-potential calculation. Physical matching requires the Lagrangian, regularization, renormalization conditions and thresholds. A cutoff term $\propto λ_{Hχ}Λ^2$ indicates Wilsonian sensitivity to thresholds, not a scheme-independent observable by itself.

The symmetry $χ\mapsto-χ$ forbids odd operators but permits both $m_χ^2χ^2$ and the even portal; it does not protect an ultralight mass. The singlet example is an operator benchmark rather than proof of GHRT viability ([Karahan and Korutlu, 2014](https://arxiv.org/abs/1404.0175)).

## 2. Periodic portal

Consider separately
$$
V_{Hχ}=ε_H(H^\dagger H)[1-\cos(χ/f)],
$$
with $[ε_H]=\mathrm{mass}^2$ and $[f]=\mathrm{mass}$. For $|χ/f|\ll1$, using $1-\cos x=x^2/2+O(x^4)$ and $H^\dagger H=v^2/2$ gives
$$
V_{Hχ}\simeq ε_H\frac{v^2}{2}\frac{χ^2}{2f^2}=\frac{ε_Hv^2}{4f^2}χ^2,
\qquad δm_χ^2=\frac{ε_Hv^2}{2f^2}.
$$
The mass dimension is two. Without cancellation, $|ε_H|/f^2\lesssim3.30\times10^{-89}$; the sign also matters for stability. Discrete periodicity does not itself enforce the continuous shift $χ\toχ+c$. An axion-like proposal must specify all breaking spurions, anomalies, gravitational assumptions and the effective potential; that matching is outstanding.

## 3. Shift-symmetric derivative portal

An alternative dimension-six EFT operator is
$$
\mathcal L_{\rm der}=\frac{c_H}{Λ^2}(H^\dagger H)∂_μχ∂^μχ.
$$
It respects $χ\toχ+c$ and generates no tree-level mass. With signature $(-,+,+,+)$ and canonical term $-\frac12(\partial χ)^2$, the Higgs vacuum gives $-\frac12 Z_χ(\partial χ)^2$, where $Z_χ=1-c_Hv^2/Λ^2$. Require $Z_χ>0$ and EFT validity. If the shift symmetry is exact throughout the quantum theory, diagrams respecting it cannot generate a potential. With soft breaking, the spurions and their corrections must be specified. See Bauer, Rostagni and Spinner, [The Axion-Higgs Portal](https://arxiv.org/abs/2207.05762), [Phys. Rev. D](https://doi.org/10.1103/PhysRevD.107.015007). This does not establish a GHRT portal or protect the mass after including $U_{\rm DE}$, $A(χ)$, gravity or other breaking terms.

## 4. Candidate protections and limitations

| Candidate | Possible protection | Outstanding check |
|---|---|---|
| $Z_2:χ\to-χ$ | Forbids odd terms. | Allows the mass and $H^\dagger Hχ^2$ portal. |
| Approximate continuous shift | Forbids a potential in the exact limit and permits derivatives. | Identify breaking by $U_{\rm DE}$, matter, portal, transition and gravity; calculate thresholds. |
| Pseudo-Nambu–Goldstone field / axion | Small, identified breaking can produce a technically natural small mass. | Periodicity alone fixes neither the total amplitude nor contributions from other sectors. |
| Classical scale symmetry / Higgs–dilaton | May give a classical flat direction and relate scales. | Trace anomalies and quantum scale generation can lift it; protection is not automatic. |

Technical naturalness asks whether a symmetry is restored when a small parameter vanishes (['t Hooft](https://doi.org/10.1007/978-1-4684-7571-5_9)); it does not establish protection in a complete GHRT model.

## 5. Verification path

1. Fix the Einstein or Jordan frame, assign SM fields to an action, and state symmetries, dimensions and EFT domain; check Higgs contributions for double counting.
2. Expand around the vacuum, derive stationarity and the full Higgs–$χ$–$φ$ mass matrix, then check eigenvalues and mixing.
3. Specify regularization, renormalization conditions and thresholds. Calculate matching and running of masses, mixing and potential operators, distinguishing finite terms from cutoff sensitivity.
4. Identify every symmetry-breaking spurion and inspect all coupled sectors, anomalies and gravitational assumptions.
5. With a fixed vacuum and parameters, compare mixing and couplings with collider, fifth-force and equivalence-principle constraints, then use the same parameters in cosmology and the thermal history.

These are benchmark derivations. No complete quantum potential, allowed parameter region or selected GHRT architecture has been established.
