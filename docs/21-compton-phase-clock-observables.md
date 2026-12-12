# 21 — Compton Phase and Clock Observables

**Status:** Conditional derivations for specified matter couplings. The universal conformal result follows from the Jordan-frame matter action. The non-universal signal is an EFT example, not a coupling selected by GHRT.

Conventions follow [02 — Minimal Mathematical Framework](02-mathematical-framework.md): signature $(-,+,+,+)$, $c=\hbar=1$ unless units are explicitly restored, Einstein metric $g_{\mu\nu}$, Jordan metric $\widetilde g_{\mu\nu}=A^2(\chi)g_{\mu\nu}$, and $A>0$. We write $\alpha_A=d\ln A/d\chi$ to distinguish it from the fine-structure constant $\alpha_{\rm em}$.

## 1. The matter action determines the phase

For a point particle with constant Jordan-frame rest mass $m_0$, universal metric coupling gives

$$S_p=-m_0\int d\widetilde s=-m_0\int A(\chi)\,ds_E.$$

Restoring units gives $S_p=-m_0c^2\int d\widetilde\tau$, so the WKB phase is

$$d\phi=\frac{dS_p}{\hbar}=-\frac{m_0c^2}{\hbar}d\widetilde\tau=-\frac{m_0c^2}{\hbar}A(\chi)d\tau_E.$$

In Einstein-frame variables, $m_E=A m_0$ and $\omega_C^E=m_Ec^2/\hbar$; in Jordan proper time, $\omega_C^J=m_0c^2/\hbar$. The factor $A$ converts between frames of the same action; it does not by itself establish a new local observable or discrete time. For a composite transition, if all constituents and interactions couple universally and the local dimensionless Standard Model parameters are constant, its local Jordan-frame energy gap is independent of $\chi$ and its Einstein-frame gap scales with $A$.

## 2. Static gravitational redshift and co-located clocks

Let the Einstein-frame spacetime be stationary, with $g_{tt}=-N_E^2$, and assume that $\chi$ is also stationary with respect to the same Killing vector. Observers at rest in these coordinates have $d\tau_E=N_Edt$, and the Jordan lapse is $N_J=A N_E$. In geometric optics the photon has conserved Killing energy $-k_t$ along its ray. Identical clocks with fixed Jordan proper frequency $\nu_0$ satisfy

$$\frac{\nu_{\rm rec}}{\nu_0}=\frac{N_{J,e}}{N_{J,r}}=\frac{N_{E,e}}{N_{E,r}}\frac{A(\chi_e)}{A(\chi_r)}.$$

This is the standard redshift expressed in the physical Jordan metric. Adding another independent “Compton redshift” requires changing the matter action. A comparison with GR must use the operationally inferred physical metric and solve for both $N_E$ and $\chi$; $A_e/A_r$ alone is not a deviation from GR. See [Lévy and Uzan (2025)](https://arxiv.org/abs/2410.17292) for clocks and redshift in scalar-tensor theories.

At one location, $\nu_i^E=A\nu_i^J$ for each transition, so $\nu_i^E/\nu_j^E=\nu_i^J/\nu_j^J$: the universal conformal factor cancels exactly. A varying local ratio requires scalar dependence of dimensionless physics or another explicit non-universal interaction.

## 3. Example: scalar-dependent electromagnetic coupling

As an optional EFT extension, include a $\chi$-dependent gauge kinetic function in the Jordan frame:

$$S_{\rm EM}=-\frac14\int d^4x\sqrt{-\widetilde g}\,B_F(\chi)\widetilde g^{\mu\rho}\widetilde g^{\nu\sigma}F_{\mu\nu}F_{\rho\sigma},\qquad B_F=e^{-d_\gamma\kappa(\chi-\chi_0)}.$$

Here $\kappa\chi$ and $d_\gamma$ are dimensionless. Canonical photon normalization gives $\alpha_{\rm em}\propto B_F^{-1}$ and $\delta\ln\alpha_{\rm em}=d_\gamma\kappa\delta\chi$. Assume the field varies slowly during interrogation, the transition remains adiabatic, and propagation is treated in geometric optics. Define the transition sensitivity

$$K_{i\alpha}=\left.\frac{\partial\ln\nu_i^J}{\partial\ln\alpha_{\rm em}}\right|_{\text{other dimensionless parameters}},\qquad \Delta K_\alpha=K_{i\alpha}-K_{j\alpha}.$$

For co-located clocks, the leading differential signal is

$$\delta\ln\left(\frac{\nu_i}{\nu_j}\right)=\Delta K_\alpha d_\gamma\kappa\delta\chi+O((\kappa\delta\chi)^2),$$

and for a slowly varying background,

$$\frac{d}{d\widetilde\tau}\ln\left(\frac{\nu_i}{\nu_j}\right)=\Delta K_\alpha d_\gamma\kappa\frac{d\chi}{d\widetilde\tau}.$$

Changes in mass ratios or other nuclear parameters add terms with their own sensitivities. For separated clocks, combine each transition's local response with the Jordan-lapse redshift, keeping the two factors distinct. The coefficients come from atomic and nuclear structure. [Damour and Donoghue (2010)](https://arxiv.org/abs/1007.2792) study scalar couplings to dimensionless Standard Model parameters and composition dependence; [Hees et al. (2016)](https://doi.org/10.1103/PhysRevLett.117.061301) present a search using clock ratios.

The prediction is conditionally falsifiable: a specified $B_F$, field profile, and choice of transitions yield a ratio shift or drift. A null result constrains the combination $d_\gamma\kappa\Delta\chi$ (or its time derivative), rather than $d_\gamma$ alone unless the field amplitude and history are independently known. A nonzero ratio change alone would not identify GHRT: experimental systematics and alternative varying-constant models must also be assessed.

## 4. Auditable scientific check

1. **Question:** Does a specified GHRT scalar produce a clock-ratio signal in addition to the universal metric redshift?
2. **Hypotheses:** State whether couplings are universal; list scalar-dependent parameters; specify $\chi(x)$, transitions, and the static or adiabatic regime. A benchmark with these values fixed is not an independent model prediction.
3. **Derivation:** Obtain the phase from the action and the redshift from the photon's conserved Killing energy, then derive each transition's local frequency dependence on dimensionless constants. Combine them while keeping metric transfer and local clock response distinct.
4. **Internal checks:** For $A=1$, recover static GR redshift; for $\chi_e=\chi_r$, eliminate endpoint scalar differences; for $d_\gamma=0$ or $\Delta K_\alpha=0$, recover cancellation in co-located clock ratios. Verify that $\kappa\delta\chi$ and logarithm arguments are dimensionless. In the complete model, independently solve the scalar equation and check conservation and the Einstein/Jordan transformation.
5. **Empirical comparison:** Use published sensitivities for the actual transitions and calibrated ratio or drift measurements. Propagate uncertainties in the profile, sensitivities, clocks, and ordinary gravitational redshift; constrain only identifiable coupling and profile combinations.
6. **Decision rule:** Exclude a benchmark only if its signal lies outside the experimental interval after declared uncertainties are included. A null co-located ratio signal does not exclude GHRT with universal conformal coupling; it constrains the non-universal extension tested.

## 5. Scope and limits

The general linear response of a ratio is $\delta\ln(\nu_i/\nu_j)=\Delta K_\alpha\delta\ln\alpha_{\rm em}+\Delta K_\mu\delta\ln(m_e/m_p)+\Delta K_q\delta\ln X_q+\cdots$, for specified dimensionless ratios $X_q$. Purely universal $A^2g_{\mu\nu}$ coupling keeps these local ratios constant. GHRT has not selected $B_F$, its coefficient or protective symmetry, or a background solution for $\chi$; consequently this note yields no numerical GHRT prediction or quantitative bound. Obtaining one requires a potential, scalar source, boundary conditions and, where applicable, a screening solution, as well as specific sensitivities and an experimental systematics model. A Compton phase proportional to proper time does not imply a fundamental time lattice or distinguish GHRT by itself.
