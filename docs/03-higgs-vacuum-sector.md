# 03 — Higgs Sector, Vacuum, and Stability

## Portal and dimensions

A typical renormalizable portal for real scalars is $\mathcal{L}_{\rm portal} = -(\lambda_{H\chi}/2)(H^\dagger H)\chi^2$, with dimensionless $\lambda_{H\chi}$. Another prior exploratory example was $V_{H\chi} = \varepsilon_H (H^\dagger H)[1 - \cos(\chi/f)]$, where $\varepsilon_H$ has **dimension mass²**. Do not interchange the two coefficients.

After electroweak symmetry breaking, $H^\dagger H \approx v^2/2$, portals modify the curvature of the scalar potential; radiative corrections and mixing must be calculated. An ultralight scale $m_\chi \sim \hbar H_0 \sim 10^{-33}\text{ eV}$ versus $m_H \approx 125\text{ GeV}$ implies a mass hierarchy of $\sim 10^{44}$ and requires protection or extreme fine-tuning. An approximate-symmetry mechanism is a candidate, not an automatic solution.

### Tree-level mass and mixing from the quartic portal

In flat space with canonical kinetic terms, take $H^\dagger H=r^2/2$ along the neutral Higgs radial direction. Keep the quartic portal above and a standalone scalar potential $U(\chi)$:

$$
V(r,\chi)=-\frac{\mu_H^2}{2}r^2+\frac{\lambda_H}{4}r^4+U(\chi)+\frac{\lambda_{H\chi}}{4}r^2\chi^2.
$$

A stationary point $(r,\chi)=(v,w)$ with $v\ne0$ obeys $\mu_H^2=\lambda_H v^2+\lambda_{H\chi}w^2/2$ and $U'(w)=-\lambda_{H\chi}v^2w/2$. The mass-squared matrix for the canonical fluctuations $(r-v,\chi-w)$ is

$$
\mathcal M^2 =
\begin{pmatrix}
2\lambda_H v^2 & \lambda_{H\chi}vw\\
\lambda_{H\chi}vw & U''(w)+\lambda_{H\chi}v^2/2
\end{pmatrix}.
$$

Both eigenvalues are strictly positive if and only if $\lambda_H>0$ and $U''(w)+\lambda_{H\chi}v^2/2>\lambda_{H\chi}^2 w^2/(2\lambda_H)$. The second condition follows from positivity of the determinant. It is a test of local quadratic stability in these two directions. The global vacuum and the loop corrections require separate analysis.

On the centered branch $w=0$, which requires $U'(0)=0$, the quadratic mixing vanishes, but the scalar curvature still shifts by $\lambda_{H\chi}v^2/2$. For $v=246\text{ GeV}$ and a target mass $m_\chi=10^{-33}\text{ eV}$, requiring the magnitude of this tree contribution alone to be at most $m_\chi^2$ gives $|\lambda_{H\chi}|\lesssim3.3\times10^{-89}$. This estimates the coupling needed if independent mass terms do not cancel. A displaced branch with $w\ne0$ and $\lambda_{H\chi}\ne0$ mixes the Higgs and scalar even through the same even portal. See [Karahan and Korutlu (2014), section 2](https://arxiv.org/abs/1404.0175) for the real singlet benchmark.

## CP violation and baryogenesis

A real portal $(H^\dagger H)F(\chi)$ with real coefficients and a CP-even scalar $F$ **does not introduce CP violation by itself**. Therefore, one cannot claim that its bubble wall filters matter against antimatter without defining CP-odd operators and kinetic mechanisms.

An exemplary EFT extension is $(c_{\rm CP}/\Lambda_{\rm CP}^2)(H^\dagger H) W^a_{\mu\nu}\widetilde W^{a\,\mu\nu}$; its presence does not guarantee generation of $\eta_B$ and must respect EDM and collider constraints. Sakharov's conditions require B violation, C/CP violation, and departure from thermal equilibrium for dynamical generation from an initially symmetric state (absent explicit alternative hypotheses).

## Matter and antimatter

The observed baryon-to-photon ratio is $\eta_B \approx 6 \times 10^{-10}$. Reheating and pair production are not sufficient to obtain it. Leptogenesis, electroweak baryogenesis, or new interactions may be studied, but one must not automatically attribute the phenomenon to the same field that nucleates the daughter region. Antimatter domains, topological walls, and CP-phase variations are distinct concepts; one does not necessarily imply the others.

## Fundamental problem

Even if a degravitation mechanism is achieved, distinguishing between a constant vacuum term and physically gravitating energy differences remains mandatory. A transition with $\Delta V$ does not solve the cosmological-constant problem.
