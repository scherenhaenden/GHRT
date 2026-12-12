# 05 — Screening and Fifth Force

Reference symmetron potential:

$$
U_{\rm eff}(\chi;\rho_{\ast}) = U_0 + \left(\frac{\rho_{\ast}}{M^2} - \mu^2\right)\frac{\chi^2}{2} + \frac{\lambda}{4}\chi^4.
$$

Here $\rho_c = \mu^2 M^2$. If $\rho_{\ast} > \rho_c$, $\chi = 0$ is the minimum; for $\rho_{\ast} < \rho_c$, the minima satisfy $\chi^2 = (\mu^2 - \rho_{\ast}/M^2)/\lambda$. This is a **continuous** pattern of symmetry breaking/restoration, not an automatic example of a first-order quantum transition. Primary literature: Hinterbichler et al., *Phys. Rev. D* **84**, 103521 (2011), https://doi.org/10.1103/PhysRevD.84.103521.

For $A = \exp(\chi^2 / (2M^2))$, $\alpha = \chi / M^2$ and $\beta = M_{\rm Pl}\chi / M^2$. The linear scalar force for point sources with equal effective coupling, in a constant-mass background, satisfies:

$$
\frac{F_\chi}{F_N} = 2\beta_{\rm eff}^2 (1 + m_{\rm eff} r) e^{-m_{\rm eff} r}.
$$

This formula depends on the linear regime; extended and screened bodies require field profiles and effective charges. Do not infer viability solely from a local minimum or a large mass.

## Minimum width for symmetry breaking in a planar cavity

Take a flat static gap of width $D$ between dense parallel walls that pin $\chi(\pm D/2)=0$. The interior has uniform $\rho_{\rm in}<\rho_c$. Define $\mu_{\rm in}^2=\mu^2-\rho_{\rm in}/M^2>0$ and assume $\lambda>0$. In natural units the energy relative to $\chi=0$, per unit wall area, is

$$
\mathcal E[\chi]=\int_{-D/2}^{D/2} dx\left[\frac12(\partial_x\chi)^2-\frac12\mu_{\rm in}^2\chi^2+\frac{\lambda}{4}\chi^4\right].
$$

The lowest eigenvalue of $-\partial_x^2$ with these boundary conditions is $\pi^2/D^2$, with eigenfunction $\cos(\pi x/D)$. The lowest squared fluctuation frequency at $\chi=0$ is therefore $\pi^2/D^2-\mu_{\rm in}^2$. For $D\le D_c=\pi/\mu_{\rm in}$ the gradient term bounds the negative quadratic term and the positive quartic makes $\chi=0$ the energy minimum, even at equality. For $D>D_c$, the lowest mode has negative squared frequency, and a small displacement along it lowers the energy.

Equivalently, at fixed width the instability requires $\rho_{\rm in}<M^2(\mu^2-\pi^2/D^2)$. Even an empty gap cannot break the symmetry for $D\le\pi/\mu$. This condition describes the continuous symmetron instability with ideal pinned walls. Finite wall penetration or a different shape changes the gradient spectrum. The first-order GHRT-VPT bubble requires its own analysis.

### Finite penetration into the walls

Replace the pinned boundaries with two identical semi-infinite walls at $|x|>D/2$. Give the walls a finite uniform density $\rho_{\rm w}>\rho_c$, so the curvature at $\chi=0$ there is $m_{\rm w}^2=\rho_{\rm w}/M^2-\mu^2>0$. Assume the same canonical gradient term everywhere and a fixed step in density, with no surface term. At the instability threshold, the lowest fluctuation has zero squared frequency. Its profile is even and has no nodes. It is proportional to $\cos(\mu_{\rm in}x)$ in the gap and to $\exp[-m_{\rm w}(|x|-D/2)]$ in the walls.

Continuity of the field and its derivative at $x=D/2$ matches their logarithmic derivatives. The nodeless root gives

$$
\mu_{\rm in}\tan(\mu_{\rm in}D_c/2)=m_{\rm w},
\qquad
D_c=\frac{2}{\mu_{\rm in}}\arctan\!\left(\frac{m_{\rm w}}{\mu_{\rm in}}\right).
$$

The quadratic fluctuation operator replaces more of the wall curvature $+m_{\rm w}^2$ with the gap curvature $-\mu_{\rm in}^2$ as $D$ grows. Its lowest eigenvalue therefore becomes negative above $D_c$. At and below $D_c$ the quadratic form is nonnegative and the positive quartic favors $\chi=0$. Finite penetration lowers the threshold relative to pinned walls. For $m_{\rm w}=\mu_{\rm in}$ it gives half the pinned width, and as $m_{\rm w}/\mu_{\rm in}\to\infty$ it approaches $\pi/\mu_{\rm in}$.

This criterion concerns the onset of a classical instability of $\chi=0$ for this planar geometry. The [nonlinear planar calculation](34-nonlinear-planar-symmetron.md) gives the nodeless profile, its stability and a pressure relative to an explicitly chosen bulk for the quartic effective potential. See [Brax and Pitschmann (2018), section IV](https://arxiv.org/abs/1712.09852) for nonlinear profiles with semi-infinite mirrors.

## GHRT-VPT benchmark tension

For the benchmark $a = 0.180$, $E_{\ast} = 2.240\text{ meV}$, $f \approx 0.411\text{ meV}$, the environmental coupling $\Delta a = \rho_{\ast} f^2 / (M^2 E_{\ast}^4)$ requires $M \approx 2.79\text{ meV}$ to produce $\Delta a = 0.01$ at mean cosmological matter density. At the nonzero minimum this gives $|\beta| \sim 1.13 \times 10^{29}$, signaling severe tension with fifth-force bounds unless screening is extraordinarily effective. With $M = M_{\rm Pl}$ and the same $f$, $\Delta a \approx 1.31 \times 10^{-62}$: environmental control is negligible at cosmological matter density. This demonstrates parameter tension; it does **not** automatically exclude every function $A$ or other mechanisms.

## Required tests

Compute masses, profiles, behavior inside/outside bodies, equivalence-principle bounds, precision torsion-balance tests, cold atoms, cosmological structure, and EFT safety. State concrete experimental bounds together with their assumptions. A vacuum cavity does not necessarily trigger a bubble: gradient energy and size matter.
