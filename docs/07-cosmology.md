# 07 — Cosmology and Persistent Expansion

Standard cosmic acceleration obeys $\ddot a / a = -(4\pi G / 3)(\rho_{\rm tot} + 3p_{\rm tot})$ for equivalent densities in $c = 1$ units. Approximately constant vacuum energy with $p \approx -\rho$ can accelerate expansion if it dominates the energy budget; no accumulated “expansion tension” appears that necessarily causes spacetime ruptures.

### Complementary hypothesis: an evolving effective contribution

P8 proposes studying whether expansion-driven changes in the effective causal connectivity of a hypothetical GHRT gravitational structure could contribute to acceleration, either independently or by coupling to another cosmological source. The bare $\Lambda$ need not vary for this *effective contribution* to evolve. This is a hypothesis, not a demonstrated cause or a solution to the cosmological-constant problem; horizons in general relativity do not by themselves switch off existing gravitational fields. See the [P8 research note](35-causal-connectivity-cosmological-expansion.md) for the provisional ansatz, conservation requirements, and falsification path.

## Reference calibration, not a GHRT prediction

Illustrative $\Lambda$CDM values: $H_0 = 67.4\text{ km/s/Mpc}$; $\Omega_m = 0.315$; $\Omega_\Lambda = 0.685$. $H_0 \approx 2.1843 \times 10^{-18}\text{ s}^{-1}$; $q_0 \approx -0.5275$; $z_{\rm accel} \approx (2\Omega_\Lambda/\Omega_m)^{1/3} - 1 \approx 0.632$; $H_\infty \approx 1.8078 \times 10^{-18}\text{ s}^{-1}$; $u_\Lambda \approx 5.253 \times 10^{-10}\text{ J/m}^3$; scale $E_\Lambda \approx 2.240\text{ meV}$. These figures are used as a comparative reference.

## Parent background and daughter regions

For ideal de Sitter, constant $\Gamma$ per four-volume and walls moving near the speed of light:

$$
\varepsilon = \frac{\Gamma}{H^4} \text{ in natural units}; \qquad \varepsilon = \frac{\Gamma c^3}{H^4} \text{ if } \Gamma \text{ is per physical spatial volume and time.}
$$
$$
V_F(t) \propto \exp\left[\left(3 - \frac{4\pi\varepsilon}{3}\right)Ht\right] \text{ at asymptotic times.}
$$

In this approximation, the **expected physical volume** of false vacuum grows if $\varepsilon < 9/(4\pi) \approx 0.716$. This is **not** a universal percolation threshold for all models, nor does it imply that an individual observer lives eternally. Notice that $\Gamma_J/H_J^4 = \Gamma_E/H_E^4$ holds strictly when the conformal factor $A(\chi)$ is constant ($C = 1$); if $\chi$ rolls ($C = 1 + d\ln A/dN \neq 1$), the two frame ratios differ by $C^4$, while the true frame-invariant nucleation count is $dN_{\rm nuc} = \Gamma_E\sqrt{-g}\,d^4x = \Gamma_J\sqrt{-\widetilde{g}}\,d^4x$.

The late-time logarithmic slope is $-4\pi\varepsilon H/3$, corresponding to an exponential timescale $\tau=3/(4\pi\varepsilon H)$. At the illustrative target $\varepsilon=0.001$ and $H=H_\infty$, this gives $\tau\simeq4.18\times10^{12}\,\mathrm{yr}$. The finite-time calculation and comparison with the rate at fixed $f$ appear in the [survival note](18-phase-survival.md#recalibrated-rates-and-finite-time-survival).

### Survival at finite times

Assume the flat de Sitter slice at $t=0$ is entirely in the false vacuum. Take constant Poisson nucleation rate $\Gamma$ per physical four-volume, zero initial bubble radius, and walls following null trajectories. In units $c=1$, bubbles formed at $t'$ can hit a comoving observer by $t$ if they nucleated within physical radius

$$
R(t',t)=e^{Ht'}\int_{t'}^t e^{-Hu}\,du=\frac{1-e^{-H(t-t')}}{H}
$$

at the time of nucleation. The Poisson probability of zero nucleations in that region gives

$$
-\ln P(t)=\frac{4\pi\Gamma}{3H^3}\int_0^t [1-e^{-Hs}]^3\,ds
=\frac{4\pi\varepsilon}{3}\left[x-\frac{11}{6}
+3e^{-x}-\frac32 e^{-2x}+\frac13 e^{-3x}\right],\qquad x=Ht.
$$

For $Ht\ll1$, $-\ln P(t)\simeq\pi\Gamma t^4/3$. At late times the logarithmic slope approaches $4\pi\varepsilon H/3$, recovering the exponential estimate above. For all $t\ge0$,

$$
1\le \frac{P(t)}{\exp[-(4\pi\varepsilon/3)Ht]}\le \exp(22\pi\varepsilon/9).
$$

The upper bound follows by integrating the deficit $1-[1-e^{-Hs}]^3$, whose integral over all positive times is $11/(6H)$. For the repository benchmark $\varepsilon=10^{-3}$, the exponential underestimates the survival probability by at most a factor of $1.00771$ under these assumptions. The short-time decay law and bound depend on the specified initial slice and wall model. See [Guth and Weinberg (1983)](https://doi.org/10.1016/0550-3213(83)90307-3) for the cosmological context.

## Local Big Bang histories

A lower-vacuum bubble inside an inflationary background (decay) and an interior higher-false-vacuum bubble capable of inflating as a daughter universe (laboratory creation) are not automatically the same mechanism. A hot history requires interior geometric evolution, sufficient energy, reheating, and mechanisms for perturbations and baryogenesis.

## Eternity condition

Persistent future inflation $\neq$ Hoyle–Bondi–Gold Steady State $\neq$ past geodesic completeness. Under its hypotheses, Borde–Guth–Vilenkin proves past incompleteness of inflating spacetimes.
