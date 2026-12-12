# Topic 7 — Linear cosmological perturbations (conditional baseline)

**Status:** derivation for a canonical scalar theory with universal conformal coupling. Not a GHRT prediction: the action, species, functions, and cosmological background still remain to be fixed.

## Assumptions and conventions

We use natural units, signature $(-,+,+,+)$, $\widetilde g_{\mu\nu}=A^2(\chi)g_{\mu\nu}$, $\alpha=d\ln A/d\chi$, and $\beta=M_{\rm Pl}\alpha$. We assume

$$S=\int\sqrt{-g}\left[\frac{M_{\rm Pl}^2}{2}R-\frac12(\partial\chi)^2-U(\chi)\right]d^4x+S_m[A^2g,\psi_m]+S_u[g,\psi_u].$$

$m$ is a coupled species and $u$ an uncoupled species; this split avoids double-counting the same sector, though GHRT must still select it. The homogeneous balance is

$$\dot\rho_m+3H(\rho_m+p_m)=-\alpha\dot\chi T_m,\qquad \ddot\chi+3H\dot\chi+U_{,\chi}=\alpha T_m,\quad T_m=-\rho_m+3p_m.$$

The exchange terms cancel when summing the sectors. For dust, $T_m=-\rho_m$ and $\dot\rho_m+3H\rho_m=\alpha\dot\chi\rho_m$.

## Linearized equation

In Newtonian gauge, $ds^2=-(1+2\Psi)dt^2+a^2(1-2\Phi)d\mathbf{x}^2$. The scalar perturbation in Fourier space satisfies

$$
\delta\ddot\chi+3H\delta\dot\chi+\left[\frac{k^2}{a^2}+U_{,\chi\chi}-\alpha_{,\chi}T_m\right]\delta\chi
=\dot\chi(\dot\Psi+3\dot\Phi)-2(U_{,\chi}-\alpha T_m)\Psi+\alpha\delta T_m.
$$

$\delta T_m$ contains density, pressure, and stress perturbations; only for ideal dust is $\delta T_m\simeq-\delta\rho_m$. In that limit, the local mass at **fixed physical density** is $m_{\rm loc}^2=U_{,\chi\chi}+\alpha_{,\chi}\rho_m$. At **fixed auxiliary density** $\rho_{\ast} = \rho_m/A$, the curvature is $U_{,\chi\chi}+\rho_{\ast}A_{,\chi\chi}=U_{,\chi\chi}+\rho_m(\alpha_{,\chi}+\alpha^2)$. The $\alpha^2\rho_m$ term appears because $\rho_m$ changes when $\rho_{\ast}$ is held fixed. Which density variable is held fixed must be explicitly stated.

The matter equation must be derived and perturbed from the same action: $\nabla_\mu T_m^{\mu\nu}=\alpha T_m\nabla^\nu\chi$. In the non-relativistic limit, the acceleration includes $-\nabla\Psi-\alpha\nabla\delta\chi$.

## Quasistatic limit and checks

For $k/a\gg H$, slowly varying background, $m_{\rm loc}^2>0$, coupled dust, small scalar time derivatives, and negligible scalar stress in the Poisson equation:

$$\left(k^2/a^2+m_{\rm loc}^2\right)\delta\chi\simeq-\alpha\delta\rho_m,\qquad -k^2\Psi/a^2\simeq\delta\rho_m/(2M_{\rm Pl}^2),\quad \Phi\simeq\Psi,$$
$$\frac{G_{\rm eff}}{G_N}\simeq1+2\beta^2\frac{k^2}{k^2+a^2m_{\rm loc}^2},\qquad G_N=(8\pi M_{\rm Pl}^2)^{-1}.$$

The verification path is: (1) vary a single action to fix the coupling sign and conserve energy; (2) linearize in a declared gauge without omitting $\delta T$ or metric terms; (3) check the difference between physical and auxiliary density; (4) explicitly impose the sub-Hubble limit to arrive at the Yukawa-type response; and (5) verify that $\alpha\to0$ or a large mass suppresses the fifth force. The $2\beta^2$ enhancement is valid only in this unscreened linear limit.

To show how the exchange enters structure growth, let $\delta_n$ be the **particle-number** contrast of coupled dust, with physical peculiar velocity $\mathbf v$ and $\theta=a^{-1}\nabla\cdot\mathbf v$. Particle-number conservation and the particle equation of motion, in the sub-Hubble Newtonian limit, are $\dot\delta_n\simeq-\theta$ and $\dot{\mathbf v}+(H+\alpha\dot\chi)\mathbf v=-a^{-1}\nabla(\Psi+\alpha\delta\chi)$. Combining them gives

$$\ddot\delta_n+(2H+\alpha\dot\chi)\dot\delta_n\simeq-\frac{k^2}{a^2}(\Psi+\alpha\delta\chi).$$

The $\alpha\dot\chi$ term is the drag from the time variation of the particle mass, $m(\chi)=A(\chi)m_0$. Only if $|\alpha\dot\chi|\ll H$ and local mass variations $|\alpha\delta\chi|$ are negligible compared to $|\delta_n|$ can one write, in addition to the previous assumptions,

$$\ddot\delta_n+2H\dot\delta_n\simeq4\pi G_N\rho_m\delta_n\left[1+2\beta^2\frac{k^2}{k^2+a^2m_{\rm loc}^2}\right].$$

In general, mass-density, number-density, field, and metric perturbations must be evolved jointly; replacing $G_N$ by $G_{\rm eff}$ in the uncoupled growth equation is not sufficient. Therefore, this does not compute $f\sigma_8$, lensing, or full stability: one must integrate the Einstein, field, and all species equations with specified initial conditions. Negative mass-squared can cause tachyonic instability; ghost, gradient, and tachyonic stability are distinct tests. Trace anomalies and thermal thresholds add sources.

References: [Amendola (2000)](https://arxiv.org/abs/astro-ph/9906073); [Ma & Bertschinger (1995)](https://arxiv.org/abs/astro-ph/9506072).
