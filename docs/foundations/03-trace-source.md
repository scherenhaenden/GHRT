# 3. Trace source for mixtures and thermal species

**Status:** derivation conditional on the universal conformal coupling of [01](01-single-action.md). Extends the ideal cases of [02 — mathematical framework](../02-mathematical-framework.md) and [04 — trace](../04-trace-coupling.md); does not fix a complete SM equation of state.

## Scalar source and kinetic moments

With signature $(-,+,+,+)$ and $T_E=-\rho_E+3p_E$, the varied equation in [02](02-variation-conservation.md) contains the matter source $-\alpha T_E=+\alpha\Theta_E$, where $\Theta_E=\rho_E-3p_E$. For an isotropic species $i$, let $q$ be the local physical momentum in the Einstein frame, $E_i=(q^2+m_i^2)^{1/2}$, $f_i(q)$ its occupation number, and $g_i$ the degeneracy. From the kinetic stress-energy tensor, $T^{00}=\int E_i\,dn_i$ and the spatial trace is $\int (q^2/E_i)\,dn_i$; dividing the latter by three gives the pressure. With $dn_i=g_i q^2 f_i(q)dq/(2\pi^2)$,

$$
\rho_{E,i}=\frac{g_i}{2\pi^2}\int_0^\infty dq\,q^2E_if_i,\qquad
p_{E,i}=\frac{g_i}{6\pi^2}\int_0^\infty dq\,\frac{q^4}{E_i}f_i,
$$

$$
\Theta_i=\rho_{E,i}-3p_{E,i}
=\frac{g_i}{2\pi^2}\int_0^\infty dq\,q^2\frac{m_i^2}{E_i}f_i.
$$

The last form is obtained by subtracting the integrands, since $E_i-q^2/E_i=m_i^2/E_i$. This verifies that the kinetic contribution of a massive population is non-negative and its source is $+\alpha\Theta_i$. For an ideal mixture, one sums the moments per species rather than replacing the trace by the total energy density. The ratio per species

$$\frac{\Theta_i}{\rho_{E,i}}=\frac{\int E_i\gamma_i^{-2}dn_i}{\int E_i dn_i},\qquad \gamma_i=E_i/m_i,$$

is an energy-weighted average.

## Limits, comparison, and example

If $q\ll m_i$, expanding $E_i\simeq m_i+q^2/(2m_i)$ shows $\Theta_i\simeq\rho_{E,i}$ (with velocity-dispersion corrections): dust is recovered. If $m_i=0$, $\Theta_i=0$ for the ideal kinetic gas. For $q\gg m_i$, the trace weight drops as $m_i^2/E_i^2$.

Numerical example: a mixture with half of its density $\rho_0/2$ in dust and half in particles with $\gamma=10$ has $\Theta=\rho_0/2+\rho_0/(2\cdot100)=0.505\rho_0$. Adding massless radiation of density $\rho_0$ leaves the trace unchanged, while the total density becomes $2\rho_0$; its trace fraction is $0.2525$. This is a transparent check that $\Theta\ne\rho_{\rm total}$ in general.

In a relativistic ideal gas in equilibrium, $f=[\exp(E/\mathcal T_E)-s]^{-1}$ with $s=+1$ for bosons and $-1$ for fermions. Expanding the integral above gives $\Theta_B=g m^2\mathcal T_E^2/12+o(m^2\mathcal T_E^2)$ and $\Theta_F=g m^2\mathcal T_E^2/24+o(m^2\mathcal T_E^2)$. For Maxwell–Boltzmann, $\Theta/\rho=m^2/(6\mathcal T_E^2)+o(m^2/\mathcal T_E^2)$, in agreement with [04](../04-trace-coupling.md). These coefficients are ideal examples; thermal masses, interactions, or chemical potentials modify them.

## Thresholds, thermodynamics, and frames

The transition from relativistic to non-relativistic appears as a smooth change of the kinetic integral, for instance

$$
\Theta_{i,\rm kin}(\mathcal T_E)=\frac{g_i}{2\pi^2}\int_0^\infty dq\,q^2
\frac{m_i^2}{\sqrt{q^2+m_i^2}}f_i(q),
$$

not as a universal step at $\mathcal T_E=m_i$. Masses, species content, and equilibrium state must be specified. For an interacting plasma, it is preferable to compute the trace from the full pressure. At zero chemical potential,

$$
\rho_E=\mathcal T_E\frac{dP}{d\mathcal T_E}-P,\qquad
\Theta_{\rm eq}=\mathcal T_E\frac{dP}{d\mathcal T_E}-4P.
$$

Interaction effects already included in $P$ must not be added again as a kinetic contribution. In operator language, the quantum trace includes mass operators and beta-function terms; their values require specifying the particle content, renormalization scheme, and order of approximation. No universal coefficient or “kick” magnitude is assumed.

If the Jordan-frame mass is constant, the point-particle action $-m_J\int d\widetilde\tau=-m_J\int A d\tau_E$ implies $m_E=A m_J$ and $\partial_\chi\ln m_E=\alpha$. At fixed Einstein-frame momentum and occupation number, differentiating $E=(q^2+m_E^2)^{1/2}$ reproduces $\partial_\chi\rho_{E,i}=\alpha\Theta_i$, a second check of the variational source. For fluids, $\rho_E=A^4\widetilde\rho$, $p_E=A^4\widetilde p$, and $T_E=A^4\widetilde T$; the Einstein-frame temperature is $\mathcal T_E=A\widetilde{\mathcal T}$. Frames must be kept consistent.

## What this checks and what it does not

The path is: derive pressure from the spatial trace of the stress-energy tensor; subtract $\rho-3p$; verify the $m^2/E$ integrand; sum over species; insert the result into the scalar equation; and recover the dust and massless-radiation limits. In equilibrium this is cross-checked against $\rho=\mathcal T\,dP/d\mathcal T-P$. Kinetic moments presuppose isotropy and quasiparticles. Anisotropic stresses, condensates, decays, vacuum energy, and out-of-equilibrium evolution require the full stress-energy tensor. Neither an SM equation of state, nor a thermal history, cosmological solution, or observable is computed here. Switching to explicit portals requires re-varying the action.
