# 04 — Universal Coupling to the Trace

Definitions in the Einstein frame: $T_E = g^{\mu\nu} T^E_{\mu\nu}$; $\widetilde g_{\mu\nu} = A^2(\chi)g_{\mu\nu}$; $\alpha = d\ln A / d\chi$; $\beta = M_{\rm Pl}\alpha$. The scalar equation schema is $\Box\chi = U_{,\chi} - \alpha T_E$.

With signature $(-,+,+,+)$, for a perfect fluid $T = -\rho + 3p$ ($\rho$ is energy density in natural units). For ideal radiation, $p = \rho/3$, hence $T = 0$. For dust, $p \approx 0$, $T \approx -\rho$. For an isotropic monoenergetic population of massive particles, $|T|/\rho = \gamma^{-2}$. This relation must not be generalized without integrating the velocity and pressure distribution.

A radiation-dominated environment does not automatically generate trace screening: quantum trace/thermal anomalies, nonrelativistic particles, and temperature corrections require separate treatment. Nor does it mean that electromagnetic waves “do not gravitate”: their tensor has zero trace but a nonzero stress-energy tensor.

For dust, define $\rho_{\ast} = \rho_E / A = A^3 \widetilde\rho$ and $U_{\rm eff} = U + \rho_{\ast}[A - 1]$. If $A = \exp(\chi^2 / (2M^2))$, in the regime $\chi^2/M^2 \ll 1$:

$$
U_{\rm eff} \approx U + \rho_{\ast}\frac{\chi^2}{2M^2}.
$$

The symbols $\rho_m$ in earlier notes must be interpreted as the appropriate nonrelativistic auxiliary density, with declared units and frames; do not replace it with total radiation density.

A universal coupling in the Jordan frame helps formulate the weak equivalence principle for matter, but does not guarantee the absence of all observable violations in other sectors.

## Trace of an isotropic momentum distribution

At a point in the Einstein frame, consider freely streaming particles of the same local mass $m>0$. Let $q=|\mathbf q|$ denote physical momentum in the local orthonormal rest frame of the distribution, and let $d n=f(q)\,d^3q$ be the number density in a momentum element, with any constant normalization absorbed into $f$. With $E=\sqrt{q^2+m^2}$ in natural units, isotropy gives

$$
\rho_E=\int E\,d n,\qquad
p_E=\frac{1}{3}\int\frac{q^2}{E}\,d n,\qquad
-T_E=\rho_E-3p_E=\int\frac{m^2}{E}\,d n.
$$

The factor $q^2/(3E)$ follows by taking one third of the spatial trace of the kinetic tensor, whose spatial components are $\int q^i q^j/E\,d n$. This is the local physical momentum version of the moments used for collisionless massive neutrinos by [Ma and Bertschinger, Eq. (52)](https://arxiv.org/abs/astro-ph/9506072).

Writing $\gamma=E/m$, the fractional trace is

$$
\frac{-T_E}{\rho_E}
=\frac{\int E\gamma^{-2}\,d n}{\int E\,d n}.
$$

Thus $\gamma^{-2}$ must be averaged with energy weights. For two isotropic groups with equal number densities and Lorentz factors $1$ and $10$, the trace fraction is $(1+1/10)/(1+10)=0.10$, while the number average of $\gamma^{-2}$ is $0.505$. A massless kinetic species adds to $\rho_E$ and contributes zero to the numerator.

For an illustrative classical Maxwell-Boltzmann distribution $f\propto e^{-E/\Theta}$, with $\Theta$ the temperature in energy units, the leading ultrarelativistic behavior is

$$
\frac{-T_E}{\rho_E}
=\frac{m^2}{6\Theta^2}+o(m^2/\Theta^2),\qquad m/\Theta\longrightarrow0.
$$

After factoring out $m^2$, the leading radial integrals in numerator and denominator are $\int_0^\infty q e^{-q/\Theta}dq=\Theta^2$ and $\int_0^\infty q^3e^{-q/\Theta}dq=6\Theta^4$. This thermal shape is an example at one instant. A collisionless population generally needs its own evolving distribution, and interaction contributions to the trace require a separate calculation.
